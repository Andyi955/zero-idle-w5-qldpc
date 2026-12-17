//! Algebraic Quantum LDPC Code Constructors (CSS and Non-CSS).
//! Includes:
//! 1. 2B-MB: Two-Block Mirror Bicycle (Non-CSS, n = 2|G|)
//! 2. SGA-1: Single-Block Lockstep Symplectic Group Algebra (Non-CSS with Y-compression, n = |G|)
//! 3. SGA-2: Two-Block Lockstep Symplectic Group Algebra (Non-CSS with Y-compression, n = 2|G|)
//! 4. Mirror & AT-Mirror: Single-Block Mirror and Automorphism-Twisted Mirror (Non-CSS, n = |G|)
//! 5. NA-2BGA: Non-Abelian & Abelian Two-Block Group Algebra (CSS, n = 2|G|)
//! 6. LP: Lifted Products (2x3 x 3x2 constant-rate w=5, 2x2 x 1x1 w=5/6, 3x3 x 1x1 w=5/6)

use crate::bitset::{Bits256, StabilizerCode};
use crate::groups::FiniteGroup;

#[inline]
fn set_left_block(rows: &mut [Bits256], row_off: usize, col_off: usize, g: &FiniteGroup, a: &[usize]) {
    let ord = g.order;
    for r in 0..ord {
        for &x in a {
            let c = g.m(g.inv[x], r);
            rows[row_off + r].toggle(col_off + c);
        }
    }
}

#[inline]
fn set_right_block(rows: &mut [Bits256], row_off: usize, col_off: usize, g: &FiniteGroup, b: &[usize]) {
    let ord = g.order;
    for r in 0..ord {
        for &y in b {
            let c = g.m(r, g.inv[y]);
            rows[row_off + r].toggle(col_off + c);
        }
    }
}

/// L(a) * J: row r has bits c = r^{-1} * x for x in a
#[inline]
fn set_left_j_block(rows: &mut [Bits256], row_off: usize, col_off: usize, g: &FiniteGroup, a: &[usize]) {
    let ord = g.order;
    for r in 0..ord {
        let rinv = g.inv[r];
        for &x in a {
            let c = g.m(rinv, x);
            rows[row_off + r].toggle(col_off + c);
        }
    }
}

/// 1. Two-Block Mirror Bicycle (2B-MB, Non-CSS, n = 2|G|)
/// H_X = [[L(a)J, L(b)J], [L(d)J, L(c)J]]
/// H_Z = [[R(c),  R(d) ], [R(b),  R(a) ]]
/// Unconditionally commutes for EVERY Abelian group G and ALL (a, b, c, d)!
pub fn build_2b_mb(g: &FiniteGroup, a: &[usize], b: &[usize], c: &[usize], d: &[usize]) -> StabilizerCode {
    let l = g.order;
    let n = 2 * l;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    // Row block 0
    set_left_j_block(&mut hx, 0, 0, g, a);
    set_left_j_block(&mut hx, 0, l, g, b);
    set_right_block(&mut hz, 0, 0, g, c);
    set_right_block(&mut hz, 0, l, g, d);
    // Row block 1
    set_left_j_block(&mut hx, l, 0, g, d);
    set_left_j_block(&mut hx, l, l, g, c);
    set_right_block(&mut hz, l, 0, g, b);
    set_right_block(&mut hz, l, l, g, a);
    StabilizerCode::new(n, hx, hz)
}

/// 2A. Single-Block Lockstep Symplectic Group Algebra (SGA-1-LL, Non-CSS, n = |G|)
/// H_X = L(a), H_Z = L(b). Commutes iff a * bar(b) == b * bar(a).
/// Overlapping elements in a & b become Y operators -> constant Y-compression!
pub fn build_sga1_ll(g: &FiniteGroup, a: &[usize], b: &[usize]) -> StabilizerCode {
    let n = g.order;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    set_left_block(&mut hx, 0, 0, g, a);
    set_left_block(&mut hz, 0, 0, g, b);
    StabilizerCode::new(n, hx, hz)
}

/// 2B. Non-Abelian Left-Right Lockstep SGA (SGA-1-LR, Non-CSS, n = |G|)
/// H_X = L(a), H_Z = R(b). Commutes automatically when a = bar(a) and b = bar(b)!
pub fn build_sga1_lr(g: &FiniteGroup, a: &[usize], b: &[usize]) -> StabilizerCode {
    let n = g.order;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    set_left_block(&mut hx, 0, 0, g, a);
    set_right_block(&mut hz, 0, 0, g, b);
    StabilizerCode::new(n, hx, hz)
}

/// 3. Two-Block Lockstep Symplectic Group Algebra (SGA-2, Non-CSS, n = 2|G|)
/// H_X = [[L(a), L(b)], [L(c), L(d)]]
/// H_Z = [[L(bar(d)), L(bar(c))], [L(bar(b)), L(bar(a))]]
/// For Abelian G, commutes iff a*d + b*c is symmetric!
/// Constant Y-compression across all 2|G| checks!
pub fn build_sga2(g: &FiniteGroup, a: &[usize], b: &[usize], c: &[usize], d: &[usize]) -> StabilizerCode {
    let l = g.order;
    let n = 2 * l;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    let ab = g.alg_bar(a);
    let bb = g.alg_bar(b);
    let cb = g.alg_bar(c);
    let db = g.alg_bar(d);
    set_left_block(&mut hx, 0, 0, g, a);
    set_left_block(&mut hx, 0, l, g, b);
    set_left_block(&mut hx, l, 0, g, c);
    set_left_block(&mut hx, l, l, g, d);

    set_left_block(&mut hz, 0, 0, g, &db);
    set_left_block(&mut hz, 0, l, g, &cb);
    set_left_block(&mut hz, l, 0, g, &bb);
    set_left_block(&mut hz, l, l, g, &ab);
    StabilizerCode::new(n, hx, hz)
}

/// 4A. Single-Block Mirror Code (Non-CSS, n = |G|)
/// S(g) = Z(A g) X(B g^{-1})  [symmetric=true] or Z(A g) X(g^{-1} B) [symmetric=false]
pub fn build_mirror(g: &FiniteGroup, a: &[usize], b: &[usize], symmetric: bool) -> StabilizerCode {
    let n = g.order;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    for r in 0..n {
        let rinv = g.inv[r];
        for &x in a {
            let q = g.m(x, r);
            hz[r].toggle(q);
        }
        for &y in b {
            let q = if symmetric { g.m(y, rinv) } else { g.m(rinv, y) };
            hx[r].toggle(q);
        }
    }
    StabilizerCode::new(n, hx, hz)
}

/// 4B. Automorphism-Twisted Mirror Code (AT-Mirror, Non-CSS, n = |G|)
/// S(g) = Z(A g) X(B * aut(g)^{-1})
pub fn build_at_mirror(g: &FiniteGroup, a: &[usize], b: &[usize], aut: &[usize]) -> StabilizerCode {
    let n = g.order;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    for r in 0..n {
        let arinv = g.inv[aut[r]];
        for &x in a {
            let q = g.m(x, r);
            hz[r].toggle(q);
        }
        for &y in b {
            let q = g.m(y, arinv);
            hx[r].toggle(q);
        }
    }
    StabilizerCode::new(n, hx, hz)
}

/// 5. Two-Block Group Algebra CSS Code (NA-2BGA, Abelian or Non-Abelian, n = 2|G|)
/// H_X = [L(a) | R(b)], H_Z = [R(bar(b)) | L(bar(a))]
pub fn build_2bga_css(g: &FiniteGroup, a: &[usize], b: &[usize]) -> StabilizerCode {
    let l = g.order;
    let n = 2 * l;
    let mut hx = vec![Bits256::zero(); n];
    let mut hz = vec![Bits256::zero(); n];
    let ab = g.alg_bar(a);
    let bb = g.alg_bar(b);
    // First l rows: pure X checks
    set_left_block(&mut hx, 0, 0, g, a);
    set_right_block(&mut hx, 0, l, g, b);
    // Next l rows: pure Z checks
    set_right_block(&mut hz, l, 0, g, &bb);
    set_left_block(&mut hz, l, l, g, &ab);
    StabilizerCode::new(n, hx, hz)
}

/// 6. General Non-Abelian / Abelian Lifted Product CSS Code LP(A, B)
/// A is m_a x n_a over F_2[G], B is m_b x n_b over F_2[G].
/// n = (n_a * n_b + m_a * m_b) * |G|
/// H_X = [L(A) (x) I_{n_b}  |  I_{m_a} (x) R(B)]   (size m_a*n_b*|G| x n) -> WAIT: check dims!
/// Let's verify exact chain complex:
/// C_2 = F_2[G]^{m_a * m_b}, C_1 = F_2[G]^{n_a * m_b} (+) F_2[G]^{m_a * n_b}, C_0 = F_2[G]^{n_a * n_b}
/// Wait: standard Panteleev-Kalachev Lifted Product with A (m_a x n_a) and B (m_b x n_b):
/// Qubits = (n_a * m_b + m_a * n_b) * |G|?
/// Let's check!
/// Let Block 1 of qubits have shape (n_a, m_b) [or (n_a, n_b)]!
/// Let's check:
/// H_X has rows indexed by (m_a, m_b):
///   Block 1: L(A) (x) I_{m_b} : maps (n_a, m_b) -> (m_a, m_b). Row wt = row_wt(A).
///   Block 2: I_{m_a} (x) R(B) : maps (m_a, n_b) -> (m_a, m_b). Row wt = row_wt(B).
///   Total H_X row weight = row_wt(A) + row_wt(B).
///   Total qubits n = (n_a * m_b + m_a * n_b) * |G|.
/// H_Z has rows indexed by (n_a, n_b):
///   Block 1: I_{n_a} (x) R(B)^T : maps (n_a, m_b) -> (n_a, n_b). Row wt = col_wt(B).
///   Block 2: L(A)^T (x) I_{n_b} : maps (m_a, n_b) -> (n_a, n_b). Row wt = col_wt(A).
///   Total H_Z row weight = col_wt(A) + col_wt(B).
/// Check H_X H_Z^T:
///   (L(A) (x) I_{m_b}) (I_{n_a} (x) R(B)) + (I_{m_a} (x) R(B)) (L(A) (x) I_{n_b})
///   = L(A) (x) R(B) + L(A) (x) R(B) = 0 mod 2 !!
/// Check dimensions:
///   - When A is 2x3 (row 3, col 2) and B is 3x2 (row 2, col 3):
///     H_X rows = 2*3 = 6 blocks, row wt = 3+2 = 5!
///     H_Z rows = 3*2 = 6 blocks, row wt = 2+3 = 5!
///     Qubits n = (3*3 + 2*2)|G| = 13|G|!
///     Rate k >= 13|G| - 12|G| = |G|!
///   - When A is 2x2 (row 3, col 3) and B is 1x1 (wt 2 or 3):
///     H_X rows = 2*1 = 2 blocks, row wt = 3+2=5 (or 3+3=6)!
///     H_Z rows = 2*1 = 2 blocks, row wt = 3+2=5 (or 3+3=6)!
///     Qubits n = (2*1 + 2*1)|G| = 4|G|!
///   - When A is 3x3 (row 3, col 3) and B is 1x1 (wt 2 or 3):
///     H_X rows = 3 blocks, H_Z rows = 3 blocks, qubits n = 6|G|!
pub fn build_lifted_product(
    g: &FiniteGroup,
    m_a: usize,
    n_a: usize,
    a: &[Vec<usize>], // length m_a * n_a, row-major
    m_b: usize,
    n_b: usize,
    b: &[Vec<usize>], // length m_b * n_b, row-major
) -> StabilizerCode {
    let l = g.order;
    let blk1 = n_a * m_b * l;
    let blk2 = m_a * n_b * l;
    let n = blk1 + blk2;
    let num_x = m_a * m_b * l;
    let num_z = n_a * n_b * l;
    let mut hx = vec![Bits256::zero(); num_x + num_z];
    let mut hz = vec![Bits256::zero(); num_x + num_z];

    // H_X rows: (i_a in 0..m_a, i_b in 0..m_b)
    for ia in 0..m_a {
        for ib in 0..m_b {
            let r_off = (ia * m_b + ib) * l;
            // Block 1: L(A[ia, ja]) at col (ja, ib)
            for ja in 0..n_a {
                let entry = &a[ia * n_a + ja];
                if !entry.is_empty() {
                    let c_off = (ja * m_b + ib) * l;
                    set_left_block(&mut hx, r_off, c_off, g, entry);
                }
            }
            // Block 2: R(B[ib, jb]) at col blk1 + (ia, jb)
            for jb in 0..n_b {
                let entry = &b[ib * n_b + jb];
                if !entry.is_empty() {
                    let c_off = blk1 + (ia * n_b + jb) * l;
                    set_right_block(&mut hx, r_off, c_off, g, entry);
                }
            }
        }
    }

    // H_Z rows: (ja in 0..n_a, jb in 0..n_b)
    for ja in 0..n_a {
        for jb in 0..n_b {
            let r_off = num_x + (ja * n_b + jb) * l;
            // Block 1: R(B[ib, jb])^T = R(bar(B[ib, jb])) at col (ja, ib)
            for ib in 0..m_b {
                let entry = &b[ib * n_b + jb];
                if !entry.is_empty() {
                    let bar = g.alg_bar(entry);
                    let c_off = (ja * m_b + ib) * l;
                    set_right_block(&mut hz, r_off, c_off, g, &bar);
                }
            }
            // Block 2: L(A[ia, ja])^T = L(bar(A[ia, ja])) at col blk1 + (ia, jb)
            for ia in 0..m_a {
                let entry = &a[ia * n_a + ja];
                if !entry.is_empty() {
                    let bar = g.alg_bar(entry);
                    let c_off = blk1 + (ia * n_b + jb) * l;
                    set_left_block(&mut hz, r_off, c_off, g, &bar);
                }
            }
        }
    }

    StabilizerCode::new(n, hx, hz)
}
