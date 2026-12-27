//! SME2-Contiguous Design X `WOTS-MT` (`w = 5, L = 64, S = 89`, `QuadFold64`) & canonical Volatile
//! `[10, 10, 14]` hypertree signer with volatile-RAM `TopCache`.

use crate::params::{N, SecretKey, WOTS_LAYER_LEN, WOTS_LEN, WOTS_STEPS, quadfold64, t_wots_chain, wots_mt_unrank};
#[cfg(feature = "std")]
use crate::params::{VOL_H0, VOL_H1, VOL_H2, VOL_L2_LEAVES, heap_slot, t_ht_node, t_wots_fold};
use blake3_servil_core::throughput::Compressor;
#[cfg(feature = "std")]
use std::cell::RefCell;

#[cfg(feature = "std")]
const HOST_WOTS_TILE: usize = 256;
#[cfg(feature = "std")]
const VOL_LOWER_LEAVES: usize = 1 << VOL_H0;
#[cfg(feature = "std")]
const _: () = assert!(VOL_H0 == VOL_H1, "canonical [10, 10, 14] lower layers share height 10");

#[cfg(feature = "std")]
struct WotsTileScratch {
    raw: Box<[[u8; N]]>,
    cur: Box<[[u8; N]]>,
    mid0: Box<[[u8; N]]>,
    mid1: Box<[[u8; N]]>,
    ctrs: Box<[u64]>,
}

#[cfg(feature = "std")]
struct LowerTreeScratch {
    tile: WotsTileScratch,
    tree_cur: Box<[[u8; N]; VOL_LOWER_LEAVES]>,
    tree_next: Box<[[u8; N]; VOL_LOWER_LEAVES / 2]>,
}

#[cfg(feature = "std")]
thread_local! {
    static WOTS_SCRATCH: RefCell<Option<LowerTreeScratch>> = const { RefCell::new(None) };
}

#[cfg(feature = "std")]
impl LowerTreeScratch {
    fn new() -> Self {
        Self {
            tile: WotsTileScratch {
                raw: vec![[0u8; N]; HOST_WOTS_TILE * WOTS_LEN].into_boxed_slice(),
                cur: vec![[0u8; N]; HOST_WOTS_TILE * WOTS_LEN].into_boxed_slice(),
                mid0: vec![[0u8; N]; HOST_WOTS_TILE * 16].into_boxed_slice(),
                mid1: vec![[0u8; N]; HOST_WOTS_TILE * 4].into_boxed_slice(),
                ctrs: vec![0u64; HOST_WOTS_TILE * 16].into_boxed_slice(),
            },
            tree_cur: vec![[0u8; N]; VOL_LOWER_LEAVES].into_boxed_slice().try_into().expect("fixed length"),
            tree_next: vec![[0u8; N]; VOL_LOWER_LEAVES / 2].into_boxed_slice().try_into().expect("fixed length"),
        }
    }

    #[inline]
    fn with<R>(f: impl FnOnce(&mut Self) -> R) -> R {
        WOTS_SCRATCH.with(|cell| {
            let mut slot = cell.borrow_mut();
            let s = slot.get_or_insert_with(Self::new);
            f(s)
        })
    }
}

/// Host volatile-RAM binary-heap cache for the canonical `[10, 10, 14]` top hypertree layer
/// (`h = 0..=14`, 1-based slots `1..32768`, `512 KiB`).
#[cfg(feature = "std")]
#[derive(Clone)]
pub(crate) struct TopCache {
    nodes: Box<[[u8; N]; 2 * VOL_L2_LEAVES]>,
}

#[cfg(feature = "std")]
impl TopCache {
    #[inline]
    pub(crate) fn root(&self) -> [u8; N] {
        self.nodes[1]
    }

    /// Copy the `VOL_H2` (`14`) authentication siblings for `leaf_idx` into `auth_out`.
    /// Pre-release `VerifyCore` verifies the full path and `H_VK` commitment before signature release.
    pub(crate) fn write_auth_path(&self, leaf_idx: usize, auth_out: &mut [u8]) {
        assert_eq!(auth_out.len(), VOL_H2 * N);
        let mut idx = leaf_idx;
        for h in 0..VOL_H2 {
            let sib = self.nodes[heap_slot(VOL_H2, h, idx ^ 1)];
            auth_out[h * N..(h + 1) * N].copy_from_slice(&sib);
            idx >>= 1;
        }
    }
}

/// Advance all 64 WOTS-MT chains in `cur` from step `0` to `4` for `(layer, pos)`, capturing
/// each signature chain element at `cut = 4 - v[c]` into `sig_out`.
fn wots_advance_and_capture(pub_oc: &Compressor, layer: u8, pos: u64, digest: &[u8; N], cur: &mut [[u8; N]], sig_out: &mut [u8]) {
    debug_assert_eq!(cur.len(), WOTS_LEN);
    debug_assert_eq!(sig_out.len(), WOTS_LAYER_LEN);
    let v = wots_mt_unrank(digest);
    for c in 0..WOTS_LEN {
        if v[c] == 4 {
            sig_out[c * N..(c + 1) * N].copy_from_slice(&cur[c]);
        }
    }
    let mut step_tmp = [[0u8; N]; WOTS_LEN];
    for step in 0..WOTS_STEPS {
        pub_oc.compress_chains_16_strided_trunc16(cur, t_wots_chain(layer, pos, 0, step), 4, 1, &mut step_tmp);
        cur.copy_from_slice(&step_tmp);
        let done_steps = step + 1;
        for c in 0..WOTS_LEN {
            if 4 - v[c] == done_steps {
                sig_out[c * N..(c + 1) * N].copy_from_slice(&cur[c]);
            }
        }
    }
}

/// Compute `count` (`<= 256`) contiguous `WOTS-MT` public keys starting at `(layer, pos_start)`,
/// leveraging Design X's SME2-contiguous `WOTS_PRF` (`pos<<5|pair`) and stride-4 `WOTS_CHAIN`
/// (`pos<<8|(c<<2)|step`), optionally capturing one `WOTS_SignCapture` leaf in the same pass!
#[cfg(feature = "std")]
#[allow(clippy::too_many_arguments)]
fn gen_wots_leaves_tile(
    sc: &mut WotsTileScratch,
    sk: &SecretKey,
    pub_bulk: &Compressor,
    pub_oc: &Compressor,
    layer: u8,
    pos_start: u64,
    count: usize,
    capture: Option<(usize, &[u8; N], &mut [u8])>,
    leaves_out: &mut [[u8; N]],
) {
    assert!(count <= HOST_WOTS_TILE && leaves_out.len() == count);
    let n_chains = count * WOTS_LEN;
    // Design X guarantees all 32*count WOTS_PRF pairs are strictly contiguous in counter space!
    sk.wots_prf_range(true, layer, pos_start, 0, &mut sc.raw[..n_chains]);

    if let Some((rel, digest, sig_out)) = capture {
        assert!(rel < count && sig_out.len() == WOTS_LAYER_LEN);
        if rel > 0 {
            let prefix = rel * WOTS_LEN;
            pub_bulk.compress_chains_16_strided_trunc16(
                &sc.raw[..prefix],
                t_wots_chain(layer, pos_start, 0, 0),
                4,
                u32::from(WOTS_STEPS),
                &mut sc.cur[..prefix],
            );
        }
        let target_base = rel * WOTS_LEN;
        let target_pos = pos_start + (rel as u64);
        sc.cur[target_base..target_base + WOTS_LEN].copy_from_slice(&sc.raw[target_base..target_base + WOTS_LEN]);
        wots_advance_and_capture(pub_oc, layer, target_pos, digest, &mut sc.cur[target_base..target_base + WOTS_LEN], sig_out);
        if rel + 1 < count {
            let suffix_start = (rel + 1) * WOTS_LEN;
            pub_bulk.compress_chains_16_strided_trunc16(
                &sc.raw[suffix_start..n_chains],
                t_wots_chain(layer, pos_start + (rel + 1) as u64, 0, 0),
                4,
                u32::from(WOTS_STEPS),
                &mut sc.cur[suffix_start..n_chains],
            );
        }
    } else {
        // Pure keygen/subtree wave: ALL 64*count chains in ONE stride-4 SIMD call!
        pub_bulk.compress_chains_16_strided_trunc16(
            &sc.raw[..n_chains],
            t_wots_chain(layer, pos_start, 0, 0),
            4,
            u32::from(WOTS_STEPS),
            &mut sc.cur[..n_chains],
        );
    }

    // Batched QuadFold64 across all `count` leaves in the tile (`16 -> 4 -> 1`).
    let m0 = count * 16;
    for l in 0..count {
        let base = t_wots_fold(layer, pos_start + l as u64, 0);
        for q in 0..16 {
            sc.ctrs[l * 16 + q] = base | (q as u64);
        }
    }
    let (b0, r0) = sc.cur[..n_chains].as_flattened().as_chunks::<64>();
    debug_assert!(r0.is_empty() && b0.len() == m0);
    pub_bulk.compress_many_at_trunc16(b0, &sc.ctrs[..m0], &mut sc.mid0[..m0]);

    let m1 = count * 4;
    for l in 0..count {
        let base = t_wots_fold(layer, pos_start + l as u64, 16);
        for q in 0..4 {
            sc.ctrs[l * 4 + q] = base | (q as u64);
        }
    }
    let (b1, r1) = sc.mid0[..m0].as_flattened().as_chunks::<64>();
    debug_assert!(r1.is_empty() && b1.len() == m1);
    pub_bulk.compress_many_at_trunc16(b1, &sc.ctrs[..m1], &mut sc.mid1[..m1]);

    for l in 0..count {
        sc.ctrs[l] = t_wots_fold(layer, pos_start + l as u64, 20);
    }
    let (b2, r2) = sc.mid1[..m1].as_flattened().as_chunks::<64>();
    debug_assert!(r2.is_empty() && b2.len() == count);
    let th2 = if count >= 64 { pub_bulk } else { pub_oc };
    th2.compress_many_at_trunc16(b2, &sc.ctrs[..count], leaves_out);
}

/// Build the full volatile-RAM top-layer `TopCache` (`h = 0..=14`) for canonical `[10, 10, 14]`.
#[cfg(feature = "std")]
pub(crate) fn build_top_cache(sk: &SecretKey) -> TopCache {
    let mut nodes: Box<[[u8; N]; 2 * VOL_L2_LEAVES]> = vec![[0u8; N]; 2 * VOL_L2_LEAVES].into_boxed_slice().try_into().expect("fixed length");
    let pub_bulk = sk.pub_bulk();
    let pub_oc = sk.pub_on_core();

    LowerTreeScratch::with(|sc| {
        let mut leaf = 0usize;
        while leaf < VOL_L2_LEAVES {
            let take = (VOL_L2_LEAVES - leaf).min(HOST_WOTS_TILE);
            let dst = &mut nodes[VOL_L2_LEAVES + leaf..VOL_L2_LEAVES + leaf + take];
            gen_wots_leaves_tile(&mut sc.tile, sk, &pub_bulk, &pub_oc, 2, leaf as u64, take, None, dst);
            leaf += take;
        }
    });

    for h in 1..=VOL_H2 {
        let np = 1usize << (VOL_H2 - h);
        let child_start = 1usize << (VOL_H2 - h + 1);
        let parent_start = 1usize << (VOL_H2 - h);
        let (parents, children) = nodes.split_at_mut(child_start);
        let (pairs, rem) = children[..2 * np].as_flattened().as_chunks::<32>();
        debug_assert!(rem.is_empty() && pairs.len() == np);
        let th = if np >= 64 { &pub_bulk } else { &pub_oc };
        th.compress_many_32_sequential_trunc16(pairs, t_ht_node(2, 0, VOL_H2 as u8, h as u8, 0), &mut parents[parent_start..parent_start + np]);
    }

    TopCache { nodes }
}

/// Sign one lower hypertree layer (`layer in 0..2`, `hl = 10`): builds all `1,024` leaves
/// (capturing WOTS signature at `leaf` in one pass), emits `wots_sig || auth_path` into
/// `layer_out`, and returns the subtree root.
#[cfg(feature = "std")]
#[allow(clippy::too_many_arguments)]
fn sign_lower_layer_host(
    sk: &SecretKey,
    pub_bulk: &Compressor,
    pub_oc: &Compressor,
    layer: u8,
    tree: u64,
    leaf: usize,
    digest: &[u8; N],
    layer_out: &mut [u8],
) -> [u8; N] {
    assert_eq!(layer_out.len(), WOTS_LAYER_LEN + VOL_H0 * N);
    let (wots_out, auth_out) = layer_out.split_at_mut(WOTS_LAYER_LEN);
    let pos_base = tree << VOL_H0;

    LowerTreeScratch::with(|sc| {
        let mut start = 0usize;
        while start < VOL_LOWER_LEAVES {
            let take = (VOL_LOWER_LEAVES - start).min(HOST_WOTS_TILE);
            let cap = if leaf >= start && leaf < start + take { Some((leaf - start, digest, &mut *wots_out)) } else { None };
            gen_wots_leaves_tile(&mut sc.tile, sk, pub_bulk, pub_oc, layer, pos_base + start as u64, take, cap, &mut sc.tree_cur[start..start + take]);
            start += take;
        }

        let mut stride = VOL_LOWER_LEAVES;
        let mut idx = leaf;
        let (mut src, mut dst): (&mut [[u8; N]], &mut [[u8; N]]) = (&mut sc.tree_cur[..], &mut sc.tree_next[..]);
        for h in 1..=VOL_H0 {
            let sib = idx ^ 1;
            auth_out[(h - 1) * N..h * N].copy_from_slice(&src[sib]);
            let np = stride / 2;
            let (pairs, rem) = src[..stride].as_flattened().as_chunks::<32>();
            debug_assert!(rem.is_empty() && pairs.len() == np);
            let th = if np >= 64 { pub_bulk } else { pub_oc };
            th.compress_many_32_sequential_trunc16(pairs, t_ht_node(layer, tree, VOL_H0 as u8, h as u8, 0), &mut dst[..np]);
            core::mem::swap(&mut src, &mut dst);
            stride = np;
            idx >>= 1;
        }
        src[0]
    })
}

/// Sign the canonical Volatile `[10, 10, 14]` hypertree using `top_cache` for Layer 2,
/// writing all WOTS signatures and Merkle auth paths into `ht_out`.
#[cfg(feature = "std")]
pub(crate) fn sign_hypertree_host(sk: &SecretKey, top_cache: &TopCache, j: u64, fors_root: [u8; N], ht_out: &mut [u8]) {
    let pub_bulk = sk.pub_bulk();
    let pub_oc = sk.pub_on_core();
    let leaf0 = (j & ((1u64 << VOL_H0) - 1)) as usize;
    let tree0 = j >> VOL_H0;
    let leaf1 = (tree0 & ((1u64 << VOL_H1) - 1)) as usize;
    let tree1 = tree0 >> VOL_H1;
    let leaf2 = tree1 as usize;

    let mut off = 0usize;
    let l0_len = WOTS_LAYER_LEN + VOL_H0 * N;
    let l0_root = sign_lower_layer_host(sk, &pub_bulk, &pub_oc, 0, tree0, leaf0, &fors_root, &mut ht_out[off..off + l0_len]);
    off += l0_len;

    let l1_len = WOTS_LAYER_LEN + VOL_H1 * N;
    let l1_root = sign_lower_layer_host(sk, &pub_bulk, &pub_oc, 1, tree1, leaf1, &l0_root, &mut ht_out[off..off + l1_len]);
    off += l1_len;

    let l2_len = WOTS_LAYER_LEN + VOL_H2 * N;
    let (wots2, auth2) = ht_out[off..off + l2_len].split_at_mut(WOTS_LAYER_LEN);
    let mut cur = [[0u8; N]; WOTS_LEN];
    sk.wots_prf_range(false, 2, leaf2 as u64, 0, &mut cur);
    wots_advance_and_capture(&pub_oc, 2, leaf2 as u64, &l1_root, &mut cur, wots2);
    top_cache.write_auth_path(leaf2, auth2);
    off += l2_len;
    debug_assert_eq!(off, ht_out.len());
}

/// Zero-alloc single-leaf `WOTS_PK` (`309` calls) for `#![no_std]` `CompactSigningKey`.
pub(crate) fn wots_pk_single(sk: &SecretKey, pub_oc: &Compressor, layer: u8, pos: u64) -> [u8; N] {
    let mut raw = [[0u8; N]; WOTS_LEN];
    let mut ends = [[0u8; N]; WOTS_LEN];
    sk.wots_prf_range(false, layer, pos, 0, &mut raw);
    pub_oc.compress_chains_16_strided_trunc16(&raw, t_wots_chain(layer, pos, 0, 0), 4, u32::from(WOTS_STEPS), &mut ends);
    quadfold64(pub_oc, layer, pos, &ends)
}

/// Zero-alloc single-leaf `WOTS_SignCapture` (`309` calls) for `#![no_std]` `CompactSigningKey`.
pub(crate) fn wots_sign_capture_single(sk: &SecretKey, pub_oc: &Compressor, layer: u8, pos: u64, digest: &[u8; N], sig_out: &mut [u8]) -> [u8; N] {
    assert_eq!(sig_out.len(), WOTS_LAYER_LEN);
    let mut cur = [[0u8; N]; WOTS_LEN];
    sk.wots_prf_range(false, layer, pos, 0, &mut cur);
    wots_advance_and_capture(pub_oc, layer, pos, digest, &mut cur, sig_out);
    quadfold64(pub_oc, layer, pos, &cur)
}
