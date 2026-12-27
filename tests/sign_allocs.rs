//! Steady-state heap allocation checks for host `SigningKey` and `quorum::verify_batch`.
//!
//! Uses a test-only counting `#[global_allocator]` to prove that after one warm-up call
//! (populating thread-local FORS and WOTS scratch buffers), signing performs zero internal
//! scratch allocations (allocating only the returned `Signature` buffer, plus the second
//! independent buffer when `glitch-hardening` is enabled) and `verify_batch` allocates nothing.
#![cfg(feature = "std")]
#![allow(unsafe_code)]

use blincs::{SigningKey, quorum::verify_batch};
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

struct CountingAlloc;

static COUNTING: AtomicBool = AtomicBool::new(false);
static ALLOCS: AtomicUsize = AtomicUsize::new(0);

// Sound: delegates every allocation call directly to `std::alloc::System`.
unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if COUNTING.load(Ordering::Relaxed) {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        if COUNTING.load(Ordering::Relaxed) {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        if COUNTING.load(Ordering::Relaxed) {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        unsafe { System.realloc(ptr, layout, new_size) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static GLOBAL: CountingAlloc = CountingAlloc;

fn count_allocs<R>(f: impl FnOnce() -> R) -> (usize, R) {
    ALLOCS.store(0, Ordering::SeqCst);
    COUNTING.store(true, Ordering::SeqCst);
    let out = f();
    COUNTING.store(false, Ordering::SeqCst);
    (ALLOCS.load(Ordering::SeqCst), out)
}

#[test]
fn steady_state_host_sign_and_verify_batch_allocate_no_internal_scratch() {
    let sk = SigningKey::from_seed(&[0x33u8; 32]);
    let vk = sk.verifying_key();
    let ctx = b"alloc-check";
    let msg = b"steady state zero scratch heap churn";

    // Warm up TLS FORS and WOTS scratch buffers once on canonical Volatile [10, 10, 14].
    let warm = sk.sign_deterministic_kat(&[0x11u8; 32], ctx, msg);
    assert!(vk.verify(ctx, msg, warm.as_bytes()).is_ok());

    // Steady-state sign must allocate only the returned `Signature(Box<[u8]>)`
    // (plus the second independent pass buffer when `glitch-hardening` is enabled).
    let expected_sign_allocs = if cfg!(feature = "glitch-hardening") { 2 } else { 1 };
    let (sign_allocs, sig) = count_allocs(|| sk.sign_deterministic_kat(&[0x22u8; 32], ctx, msg));
    assert_eq!(sign_allocs, expected_sign_allocs, "steady-state sign_hypertree_host must reuse TLS scratch without per-sign Vec allocations");
    assert!(vk.verify(ctx, msg, sig.as_bytes()).is_ok());

    // `verify_batch` across >16 signatures must allocate zero heap memory.
    let items = [(vk, sig.as_bytes().as_slice()); 20];
    let (verify_allocs, res) = count_allocs(|| verify_batch(&items, ctx, msg));
    assert_eq!(res, Ok(()));
    assert_eq!(verify_allocs, 0, "verify_batch must perform zero heap allocations");
}
