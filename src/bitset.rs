//! Bit-parallel GF(2) symplectic linear algebra & randomized Symplectic ISD
//! Supports up to MAX_QUBITS = 384 (768 symplectic bits = 12 x u64).

pub const MAX_WORDS: usize = 12; // 768 bits total -> up to 384 qubits
pub const HALF_WORDS: usize = 6; // 384 bits for X or Z separately

#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Bits512 {
    pub w: [u64; MAX_WORDS],
}

impl Bits512 {
    #[inline(always)]
    pub const fn zero() -> Self {
        Self { w: [0; MAX_WORDS] }
    }

    #[inline(always)]
    pub fn set(&mut self, bit: usize) {
        self.w[bit >> 6] |= 1u64 << (bit & 63);
    }

    #[inline(always)]
    pub fn toggle(&mut self, bit: usize) {
        self.w[bit >> 6] ^= 1u64 << (bit & 63);
    }

    #[inline(always)]
    pub fn get(&self, bit: usize) -> bool {
        ((self.w[bit >> 6] >> (bit & 63)) & 1) != 0
    }

    #[inline(always)]
    pub fn xor_assign(&mut self, other: &Self, words: usize) {
        for i in 0..words {
            self.w[i] ^= other.w[i];
        }
    }

    #[inline(always)]
    pub fn is_zero(&self, words: usize) -> bool {
        let mut acc = 0u64;
        for i in 0..words {
            acc |= self.w[i];
        }
        acc == 0
    }

    #[inline(always)]
    pub fn popcount(&self, words: usize) -> u32 {
        let mut c = 0u32;
        for i in 0..words {
            c += self.w[i].count_ones();
        }
        c
    }

    #[inline(always)]
    pub fn dot_parity(&self, other: &Self, words: usize) -> u32 {
        let mut acc = 0u32;
        for i in 0..words {
            acc ^= (self.w[i] & other.w[i]).count_ones();
        }
        acc & 1
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Bits256 {
    pub w: [u64; HALF_WORDS],
}

impl Bits256 {
    #[inline(always)]
    pub const fn zero() -> Self {
        Self { w: [0; HALF_WORDS] }
    }

    #[inline(always)]
    pub fn set(&mut self, bit: usize) {
        self.w[bit >> 6] |= 1u64 << (bit & 63);
    }

    #[inline(always)]
    pub fn toggle(&mut self, bit: usize) {
        self.w[bit >> 6] ^= 1u64 << (bit & 63);
    }

    #[inline(always)]
    pub fn get(&self, bit: usize) -> bool {
        ((self.w[bit >> 6] >> (bit & 63)) & 1) != 0
    }

    #[inline(always)]
    pub fn xor_assign(&mut self, other: &Self, words: usize) {
        for i in 0..words {
            self.w[i] ^= other.w[i];
        }
    }

    #[inline(always)]
    pub fn is_zero(&self, words: usize) -> bool {
        let mut acc = 0u64;
        for i in 0..words {
            acc |= self.w[i];
        }
        acc == 0
    }

    #[inline(always)]
    pub fn popcount(&self, words: usize) -> u32 {
        let mut c = 0u32;
        for i in 0..words {
            c += self.w[i].count_ones();
        }
        c
    }

    #[inline(always)]
    pub fn pauli_weight(x: &Self, z: &Self, words: usize) -> u32 {
        let mut c = 0u32;
        for i in 0..words {
            c += (x.w[i] | z.w[i]).count_ones();
        }
        c
    }

    #[inline(always)]
    pub fn pauli_weight_xor(x1: &Self, z1: &Self, x2: &Self, z2: &Self, words: usize) -> u32 {
        let mut c = 0u32;
        for i in 0..words {
            c += ((x1.w[i] ^ x2.w[i]) | (z1.w[i] ^ z2.w[i])).count_ones();
        }
        c
    }

    #[inline(always)]
    pub fn symp_inner(x1: &Self, z1: &Self, x2: &Self, z2: &Self, words: usize) -> u32 {
        let mut acc = 0u32;
        for i in 0..words {
            acc ^= ((x1.w[i] & z2.w[i]) ^ (z1.w[i] & x2.w[i])).count_ones();
        }
        acc & 1
    }
}

/// A general quantum stabilizer code on `n` qubits (n <= 256).
/// Stabilizer rows are stored as (hx[i], hz[i]).
#[derive(Clone)]
pub struct StabilizerCode {
    pub n: usize,
    pub hx: Vec<Bits256>,
    pub hz: Vec<Bits256>,
}

impl StabilizerCode {
    pub fn new(n: usize, hx: Vec<Bits256>, hz: Vec<Bits256>) -> Self {
        assert!(n <= 384, "n={} exceeds max 384", n);
        assert_eq!(hx.len(), hz.len());
        Self { n, hx, hz }
    }

    #[inline]
    pub fn qwords(&self) -> usize {
        (self.n + 63) >> 6
    }

    #[inline]
    pub fn swords(&self) -> usize {
        (2 * self.n + 63) >> 6
    }

    /// Verify exact symplectic commutativity of all stabilizer generators.
    pub fn verify_commuting(&self) -> bool {
        let m = self.hx.len();
        let qw = self.qwords();
        for i in 0..m {
            for j in (i + 1)..m {
                if Bits256::symp_inner(&self.hx[i], &self.hz[i], &self.hx[j], &self.hz[j], qw) != 0 {
                    return false;
                }
            }
        }
        true
    }

    /// Maximum Pauli check weight across all non-zero rows.
    pub fn max_check_weight(&self) -> u32 {
        let qw = self.qwords();
        let mut mx = 0u32;
        for i in 0..self.hx.len() {
            let w = Bits256::pauli_weight(&self.hx[i], &self.hz[i], qw);
            if w > mx {
                mx = w;
            }
        }
        mx
    }

    /// Average non-zero Pauli check weight and max qubit degree.
    pub fn weight_stats(&self) -> (u32, u32, u32, usize) {
        let qw = self.qwords();
        let mut max_w = 0u32;
        let mut min_w = u32::MAX;
        let mut y_count = 0usize;
        let mut deg = vec![0u32; self.n];
        for i in 0..self.hx.len() {
            let w = Bits256::pauli_weight(&self.hx[i], &self.hz[i], qw);
            if w == 0 {
                continue;
            }
            if w > max_w { max_w = w; }
            if w < min_w { min_w = w; }
            for word in 0..qw {
                let both = self.hx[i].w[word] & self.hz[i].w[word];
                y_count += both.count_ones() as usize;
                let mut sup = self.hx[i].w[word] | self.hz[i].w[word];
                while sup != 0 {
                    let b = sup.trailing_zeros() as usize;
                    let q = (word << 6) + b;
                    if q < self.n {
                        deg[q] += 1;
                    }
                    sup &= sup - 1;
                }
            }
        }
        let max_deg = deg.into_iter().max().unwrap_or(0);
        if min_w == u32::MAX { min_w = 0; }
        (min_w, max_w, max_deg, y_count)
    }

    /// Check if the Tanner graph (qubits connected if they share a check) is connected.
    pub fn is_connected(&self) -> bool {
        if self.n == 0 {
            return true;
        }
        let qw = self.qwords();
        let m = self.hx.len();
        // Build qubit -> checks adjacency
        let mut q2c: Vec<Vec<usize>> = vec![Vec::new(); self.n];
        let mut c2q: Vec<Vec<usize>> = vec![Vec::new(); m];
        for i in 0..m {
            for word in 0..qw {
                let mut sup = self.hx[i].w[word] | self.hz[i].w[word];
                while sup != 0 {
                    let b = sup.trailing_zeros() as usize;
                    let q = (word << 6) + b;
                    if q < self.n {
                        q2c[q].push(i);
                        c2q[i].push(q);
                    }
                    sup &= sup - 1;
                }
            }
        }
        let mut vis_q = vec![false; self.n];
        let mut vis_c = vec![false; m];
        let mut stack = vec![0usize];
        vis_q[0] = true;
        let mut count = 1usize;
        while let Some(q) = stack.pop() {
            for &c in &q2c[q] {
                if !vis_c[c] {
                    vis_c[c] = true;
                    for &nq in &c2q[c] {
                        if !vis_q[nq] {
                            vis_q[nq] = true;
                            count += 1;
                            stack.push(nq);
                        }
                    }
                }
            }
        }
        count == self.n
    }

    /// Check if code is manifestly CSS (every non-zero check is pure-X or pure-Z).
    pub fn is_manifestly_css(&self) -> bool {
        let qw = self.qwords();
        for i in 0..self.hx.len() {
            let has_x = !self.hx[i].is_zero(qw);
            let has_z = !self.hz[i].is_zero(qw);
            if has_x && has_z {
                return false;
            }
        }
        true
    }

    /// Check if every qubit sees at least two distinct Paulis, or all three {X, Y, Z}.
    /// Note: if a single-qubit Clifford maps the stabilizer generators to CSS, every qubit
    /// can see at most 2 distinct Paulis across checks? NO - even a CSS code only sees X and Z
    /// (2 Paulis) on each qubit; if a qubit sees X, Y, AND Z across the *minimal* checks,
    /// no single-qubit Clifford can make those generators CSS (still need to check group CSS-ness
    /// in Python verifier!). Here we just count qubits seeing all 3 Paulis {X, Y, Z}.
    pub fn qubits_seeing_all_3_paulis(&self) -> usize {
        let qw = self.qwords();
        let mut seen = vec![0u8; self.n];
        for i in 0..self.hx.len() {
            for word in 0..qw {
                let x = self.hx[i].w[word];
                let z = self.hz[i].w[word];
                let mut m_x = x & !z;
                let mut m_z = z & !x;
                let mut m_y = x & z;
                while m_x != 0 {
                    let q = (word << 6) + m_x.trailing_zeros() as usize;
                    if q < self.n { seen[q] |= 1; }
                    m_x &= m_x - 1;
                }
                while m_z != 0 {
                    let q = (word << 6) + m_z.trailing_zeros() as usize;
                    if q < self.n { seen[q] |= 2; }
                    m_z &= m_z - 1;
                }
                while m_y != 0 {
                    let q = (word << 6) + m_y.trailing_zeros() as usize;
                    if q < self.n { seen[q] |= 4; }
                    m_y &= m_y - 1;
                }
            }
        }
        seen.into_iter().filter(|&s| s == 7).count()
    }

    /// Pack stabilizers into 2n-bit symplectic rows [hx | hz] and compute rank & k = n - rank.
    pub fn compute_k(&self) -> usize {
        let sw = self.swords();
        let n = self.n;
        let mut rows: Vec<Bits512> = Vec::with_capacity(self.hx.len());
        for i in 0..self.hx.len() {
            let mut r = Bits512::zero();
            for q in 0..n {
                if self.hx[i].get(q) { r.set(q); }
                if self.hz[i].get(q) { r.set(n + q); }
            }
            rows.push(r);
        }
        let rank = gf2_rank_inplace(&mut rows, 2 * n, sw);
        n.saturating_sub(rank)
    }

    /// Compute full basis of stabilizer group S (dim r) and logical quotient N(S)/S (dim 2k).
    /// Returns (k, stab_basis, log_basis) where each element is (e_x, e_z).
    pub fn compute_normalizer_and_logicals(&self) -> (usize, Vec<(Bits256, Bits256)>, Vec<(Bits256, Bits256)>) {
        let n = self.n;
        let sw = self.swords();
        let cols = 2 * n;

        // 1. RREF of S = rowspace([H_X | H_Z])
        let mut s_rows: Vec<Bits512> = Vec::with_capacity(self.hx.len());
        for i in 0..self.hx.len() {
            let mut r = Bits512::zero();
            for q in 0..n {
                if self.hx[i].get(q) { r.set(q); }
                if self.hz[i].get(q) { r.set(n + q); }
            }
            s_rows.push(r);
        }
        let (s_pivots, s_rref) = gf2_rref(s_rows, cols, sw);
        let r = s_pivots.len();
        let k = n.saturating_sub(r);
        if k == 0 {
            return (0, Vec::new(), Vec::new());
        }

        // 2. RREF of [H_Z | H_X] to find N(S) = ker([H_Z | H_X])
        let mut dual_rows: Vec<Bits512> = Vec::with_capacity(self.hx.len());
        for i in 0..self.hx.len() {
            let mut row = Bits512::zero();
            for q in 0..n {
                if self.hz[i].get(q) { row.set(q); }
                if self.hx[i].get(q) { row.set(n + q); }
            }
            dual_rows.push(row);
        }
        let (d_pivots, d_rref) = gf2_rref(dual_rows, cols, sw);
        let mut is_pivot = vec![false; cols];
        for &p in &d_pivots {
            is_pivot[p] = true;
        }
        // Construct nullspace basis vectors of [H_Z | H_X]
        let mut norm_vecs: Vec<Bits512> = Vec::with_capacity(cols - d_pivots.len());
        for free_col in 0..cols {
            if !is_pivot[free_col] {
                let mut v = Bits512::zero();
                v.set(free_col);
                for (row_idx, &piv_col) in d_pivots.iter().enumerate() {
                    if d_rref[row_idx].get(free_col) {
                        v.set(piv_col);
                    }
                }
                norm_vecs.push(v);
            }
        }

        // 3. Extract 2k logical operators linearly independent modulo S
        // Maintain reduced basis starting from s_rref (already in RREF with s_pivots)
        let mut aug_pivots = s_pivots.clone();
        let mut aug_rows = s_rref.clone();
        let mut log_vecs: Vec<Bits512> = Vec::with_capacity(2 * k);

        for v in norm_vecs {
            let mut rem = v;
            for (idx, &p) in aug_pivots.iter().enumerate() {
                if rem.get(p) {
                    rem.xor_assign(&aug_rows[idx], sw);
                }
            }
            if !rem.is_zero(sw) {
                // Find first set bit
                let first_bit = first_set_bit(&rem, sw);
                aug_pivots.push(first_bit);
                aug_rows.push(rem);
                log_vecs.push(v);
                if log_vecs.len() == 2 * k {
                    break;
                }
            }
        }

        // Convert to (Bits256, Bits256)
        let unpack = |v: &Bits512| -> (Bits256, Bits256) {
            let mut ex = Bits256::zero();
            let mut ez = Bits256::zero();
            for q in 0..n {
                if v.get(q) { ex.set(q); }
                if v.get(n + q) { ez.set(q); }
            }
            (ex, ez)
        };

        let stab_basis: Vec<(Bits256, Bits256)> = s_rref.iter().map(unpack).collect();
        let log_basis: Vec<(Bits256, Bits256)> = log_vecs.iter().map(unpack).collect();
        (k, stab_basis, log_basis)
    }

    /// Fast CSS-specific rank & distance estimator (much faster when manifestly CSS!).
    /// Returns (k, d_x_ub, d_z_ub)
    pub fn estimate_distance_css(&self, trials: usize, rng: &mut XorShift64) -> (usize, u32, u32) {
        let n = self.n;
        let qw = self.qwords();
        // Separate pure-X and pure-Z checks
        let mut x_checks: Vec<Bits256> = Vec::new();
        let mut z_checks: Vec<Bits256> = Vec::new();
        for i in 0..self.hx.len() {
            let has_x = !self.hx[i].is_zero(qw);
            let has_z = !self.hz[i].is_zero(qw);
            if has_x && !has_z {
                x_checks.push(self.hx[i]);
            } else if has_z && !has_x {
                z_checks.push(self.hz[i]);
            }
        }
        let (x_piv, x_rref) = gf2_rref_256(x_checks, n, qw);
        let (z_piv, z_rref) = gf2_rref_256(z_checks, n, qw);
        let rx = x_piv.len();
        let rz = z_piv.len();
        let k = n.saturating_sub(rx + rz);
        if k == 0 {
            return (0, 0, 0);
        }

        // X-distance: min weight of v in ker(H_Z) \ rowspace(H_X)
        let dx = css_isd_half(&x_piv, &x_rref, &z_piv, &z_rref, n, qw, k, trials, rng);
        if dx <= 2 {
            return (k, dx, dx);
        }
        // Z-distance: min weight of v in ker(H_X) \ rowspace(H_Z)
        let dz = css_isd_half(&z_piv, &z_rref, &x_piv, &x_rref, n, qw, k, trials, rng);
        (k, dx, dz)
    }

    /// General Symplectic Randomized ISD distance upper bound for ANY stabilizer code (CSS or Non-CSS).
    /// Returns (k, d_ub, best_logical_op)
    pub fn estimate_distance_symplectic(
        &self,
        trials: usize,
        rng: &mut XorShift64,
    ) -> (usize, u32, (Bits256, Bits256)) {
        let (k, stab, logs) = self.compute_normalizer_and_logicals();
        if k == 0 || logs.is_empty() {
            return (0, 0, (Bits256::zero(), Bits256::zero()));
        }
        let n = self.n;
        let qw = self.qwords();
        let r = stab.len();
        let m_tot = r + logs.len();

        // Build full generator matrix of N(S) with tags marking logical rows (u128 bitmask up to 128 logicals)
        let mut base_x: Vec<Bits256> = Vec::with_capacity(m_tot);
        let mut base_z: Vec<Bits256> = Vec::with_capacity(m_tot);
        let mut base_tag: Vec<u128> = Vec::with_capacity(m_tot);

        for &(sx, sz) in &stab {
            base_x.push(sx);
            base_z.push(sz);
            base_tag.push(0u128);
        }
        let mut best_d = u32::MAX;
        let mut best_op = (Bits256::zero(), Bits256::zero());

        for (idx, &(lx, lz)) in logs.iter().enumerate() {
            base_x.push(lx);
            base_z.push(lz);
            // If 2k > 128, wrap safely (rare since k <= 64 typically)
            let tag = if idx < 128 { 1u128 << idx } else { 1u128 << (idx % 128) };
            base_tag.push(tag);
            let w = Bits256::pauli_weight(&lx, &lz, qw);
            if w < best_d {
                best_d = w;
                best_op = (lx, lz);
            }
        }

        let mut perm: Vec<usize> = (0..n).collect();
        let mut wx = vec![Bits256::zero(); m_tot];
        let mut wz = vec![Bits256::zero(); m_tot];
        let mut wtag = vec![0u128; m_tot];

        for trial in 0..trials {
            // Shuffle qubit order
            for i in (1..n).rev() {
                let j = (rng.next_u64() as usize) % (i + 1);
                perm.swap(i, j);
            }
            wx.copy_from_slice(&base_x);
            wz.copy_from_slice(&base_z);
            wtag.copy_from_slice(&base_tag);

            // Eliminate columns in qubit-paired order (X_q, Z_q) or (Z_q, X_q) randomly!
            // Pairing X_q and Z_q consecutively forces pivot qubits to be identity on remaining rows!
            let flip_xz = (trial & 1) != 0;
            let mut cur_row = 0usize;
            for &q in &perm {
                if cur_row >= m_tot {
                    break;
                }
                let order = if flip_xz { [true, false] } else { [false, true] };
                for &is_z in &order {
                    if cur_row >= m_tot {
                        break;
                    }
                    // Find pivot
                    let mut piv = None;
                    for row in cur_row..m_tot {
                        let bit = if is_z { wz[row].get(q) } else { wx[row].get(q) };
                        if bit {
                            piv = Some(row);
                            break;
                        }
                    }
                    if let Some(p) = piv {
                        if p != cur_row {
                            wx.swap(p, cur_row);
                            wz.swap(p, cur_row);
                            wtag.swap(p, cur_row);
                        }
                        let px = wx[cur_row];
                        let pz = wz[cur_row];
                        let pt = wtag[cur_row];
                        for row in 0..m_tot {
                            if row != cur_row {
                                let bit = if is_z { wz[row].get(q) } else { wx[row].get(q) };
                                if bit {
                                    wx[row].xor_assign(&px, qw);
                                    wz[row].xor_assign(&pz, qw);
                                    wtag[row] ^= pt;
                                }
                            }
                        }
                        cur_row += 1;
                    }
                }
            }

            // Inspect all single rows with non-zero logical tag
            let mut log_rows: Vec<usize> = Vec::with_capacity(m_tot);
            for row in 0..m_tot {
                if wtag[row] != 0 {
                    let w = Bits256::pauli_weight(&wx[row], &wz[row], qw);
                    if w < best_d {
                        best_d = w;
                        best_op = (wx[row], wz[row]);
                        if best_d <= 2 {
                            return (k, best_d, best_op);
                        }
                    }
                    log_rows.push(row);
                }
            }

            // Pairwise combinations (logical + any other row with distinct tag)
            // Focus on low-weight rows (<= best_d + 4) for speed!
            let limit = best_d + 5;
            let mut cand_rows: Vec<usize> = Vec::new();
            for row in 0..m_tot {
                let w = Bits256::pauli_weight(&wx[row], &wz[row], qw);
                if w <= limit {
                    cand_rows.push(row);
                }
            }
            for a_idx in 0..cand_rows.len() {
                let ra = cand_rows[a_idx];
                let ta = wtag[ra];
                for b_idx in (a_idx + 1)..cand_rows.len() {
                    let rb = cand_rows[b_idx];
                    if (ta ^ wtag[rb]) != 0 {
                        let w = Bits256::pauli_weight_xor(&wx[ra], &wz[ra], &wx[rb], &wz[rb], qw);
                        if w < best_d {
                            best_d = w;
                            let mut cx = wx[ra];
                            let mut cz = wz[ra];
                            cx.xor_assign(&wx[rb], qw);
                            cz.xor_assign(&wz[rb], qw);
                            best_op = (cx, cz);
                            if best_d <= 2 {
                                return (k, best_d, best_op);
                            }
                        }
                    }
                }
            }
        }
        (k, best_d, best_op)
    }
}

fn css_isd_half(
    s_piv: &[usize],
    s_rref: &[Bits256],
    d_piv: &[usize],
    d_rref: &[Bits256],
    n: usize,
    qw: usize,
    k: usize,
    trials: usize,
    rng: &mut XorShift64,
) -> u32 {
    // Nullspace of d_rref
    let mut is_p = vec![false; n];
    for &p in d_piv { is_p[p] = true; }
    let mut ker: Vec<Bits256> = Vec::with_capacity(n - d_piv.len());
    for fc in 0..n {
        if !is_p[fc] {
            let mut v = Bits256::zero();
            v.set(fc);
            for (ri, &pc) in d_piv.iter().enumerate() {
                if d_rref[ri].get(fc) { v.set(pc); }
            }
            ker.push(v);
        }
    }
    // Extract k logical rows mod s_rref
    let mut ap = s_piv.to_vec();
    let mut ar = s_rref.to_vec();
    let mut logs: Vec<Bits256> = Vec::with_capacity(k);
    for v in ker {
        let mut rem = v;
        for (idx, &p) in ap.iter().enumerate() {
            if rem.get(p) { rem.xor_assign(&ar[idx], qw); }
        }
        if !rem.is_zero(qw) {
            let fb = first_set_bit_256(&rem, qw);
            ap.push(fb);
            ar.push(rem);
            logs.push(v);
            if logs.len() == k { break; }
        }
    }
    let m_tot = s_rref.len() + logs.len();
    let mut base: Vec<Bits256> = Vec::with_capacity(m_tot);
    let mut base_tag: Vec<u128> = Vec::with_capacity(m_tot);
    let mut best_d = u32::MAX;
    for &s in s_rref {
        base.push(s);
        base_tag.push(0);
    }
    for (i, &l) in logs.iter().enumerate() {
        base.push(l);
        base_tag.push(1u128 << (i % 128));
        let w = l.popcount(qw);
        if w < best_d { best_d = w; }
    }
    if best_d <= 2 { return best_d; }

    let mut perm: Vec<usize> = (0..n).collect();
    let mut wv = vec![Bits256::zero(); m_tot];
    let mut wt = vec![0u128; m_tot];

    for _ in 0..trials {
        for i in (1..n).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            perm.swap(i, j);
        }
        wv.copy_from_slice(&base);
        wt.copy_from_slice(&base_tag);
        let mut cur = 0usize;
        for &c in &perm {
            if cur >= m_tot { break; }
            let mut piv = None;
            for r in cur..m_tot {
                if wv[r].get(c) { piv = Some(r); break; }
            }
            if let Some(p) = piv {
                if p != cur { wv.swap(p, cur); wt.swap(p, cur); }
                let pv = wv[cur];
                let pt = wt[cur];
                for r in 0..m_tot {
                    if r != cur && wv[r].get(c) {
                        wv[r].xor_assign(&pv, qw);
                        wt[r] ^= pt;
                    }
                }
                cur += 1;
            }
        }
        let mut cands: Vec<usize> = Vec::new();
        for r in 0..m_tot {
            let w = wv[r].popcount(qw);
            if wt[r] != 0 && w < best_d {
                best_d = w;
                if best_d <= 2 { return best_d; }
            }
            if w <= best_d + 4 { cands.push(r); }
        }
        for i in 0..cands.len() {
            let ra = cands[i];
            let ta = wt[ra];
            for j in (i + 1)..cands.len() {
                let rb = cands[j];
                if (ta ^ wt[rb]) != 0 {
                    let mut c = 0u32;
                    for wd in 0..qw {
                        c += (wv[ra].w[wd] ^ wv[rb].w[wd]).count_ones();
                    }
                    if c < best_d {
                        best_d = c;
                        if best_d <= 2 { return best_d; }
                    }
                }
            }
        }
    }
    best_d
}

pub fn gf2_rank_inplace(rows: &mut [Bits512], cols: usize, words: usize) -> usize {
    let m = rows.len();
    let mut r = 0usize;
    for c in 0..cols {
        let mut piv = None;
        for i in r..m {
            if rows[i].get(c) {
                piv = Some(i);
                break;
            }
        }
        if let Some(p) = piv {
            if p != r {
                rows.swap(p, r);
            }
            let pr = rows[r];
            for i in (r + 1)..m {
                if rows[i].get(c) {
                    rows[i].xor_assign(&pr, words);
                }
            }
            r += 1;
            if r == m { break; }
        }
    }
    r
}

pub fn gf2_rref(mut rows: Vec<Bits512>, cols: usize, words: usize) -> (Vec<usize>, Vec<Bits512>) {
    let m = rows.len();
    let mut pivots = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        let mut piv = None;
        for i in r..m {
            if rows[i].get(c) {
                piv = Some(i);
                break;
            }
        }
        if let Some(p) = piv {
            if p != r {
                rows.swap(p, r);
            }
            let pr = rows[r];
            for i in 0..m {
                if i != r && rows[i].get(c) {
                    rows[i].xor_assign(&pr, words);
                }
            }
            pivots.push(c);
            r += 1;
            if r == m { break; }
        }
    }
    rows.truncate(r);
    (pivots, rows)
}

pub fn gf2_rref_256(mut rows: Vec<Bits256>, cols: usize, words: usize) -> (Vec<usize>, Vec<Bits256>) {
    let m = rows.len();
    let mut pivots = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        let mut piv = None;
        for i in r..m {
            if rows[i].get(c) {
                piv = Some(i);
                break;
            }
        }
        if let Some(p) = piv {
            if p != r { rows.swap(p, r); }
            let pr = rows[r];
            for i in 0..m {
                if i != r && rows[i].get(c) {
                    rows[i].xor_assign(&pr, words);
                }
            }
            pivots.push(c);
            r += 1;
            if r == m { break; }
        }
    }
    rows.truncate(r);
    (pivots, rows)
}

#[inline]
fn first_set_bit(b: &Bits512, words: usize) -> usize {
    for w in 0..words {
        if b.w[w] != 0 {
            return (w << 6) + b.w[w].trailing_zeros() as usize;
        }
    }
    0
}

#[inline]
fn first_set_bit_256(b: &Bits256, words: usize) -> usize {
    for w in 0..words {
        if b.w[w] != 0 {
            return (w << 6) + b.w[w].trailing_zeros() as usize;
        }
    }
    0
}

/// Fast deterministic PRNG (SplitMix64 / XorShift64*)
#[derive(Clone, Copy)]
pub struct XorShift64 {
    state: u64,
}

impl XorShift64 {
    pub fn new(seed: u64) -> Self {
        let s = if seed == 0 { 0x9e3779b97f4a7c15 } else { seed };
        Self { state: s }
    }
    #[inline(always)]
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    #[inline(always)]
    pub fn gen_range(&mut self, upper: usize) -> usize {
        (self.next_u64() as usize) % upper
    }
}
