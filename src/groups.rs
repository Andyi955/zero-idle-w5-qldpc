//! Exact Finite Group Library (Abelian & Non-Abelian) with multiplication tables,
//! inverses, group algebra operations over F_2[G], and involutive automorphisms.

#[derive(Clone)]
pub struct FiniteGroup {
    pub name: String,
    pub order: usize,
    pub is_abelian: bool,
    /// mul[a * order + b] = a * b
    pub mul: Vec<usize>,
    /// inv[a] = a^{-1}
    pub inv: Vec<usize>,
    /// Involutions / order-2 automorphisms of G (always includes identity? No, only non-trivial ones if desired)
    pub aut2: Vec<Vec<usize>>,
}

impl FiniteGroup {
    pub fn from_mul_table(name: String, order: usize, mul: Vec<usize>) -> Self {
        assert_eq!(mul.len(), order * order);
        // Find identity (element e with e*x = x*e = x)
        let mut id = None;
        for e in 0..order {
            let mut ok = true;
            for x in 0..order {
                if mul[e * order + x] != x || mul[x * order + e] != x {
                    ok = false;
                    break;
                }
            }
            if ok {
                id = Some(e);
                break;
            }
        }
        let id = id.expect(&format!("No identity in group {}", name));
        assert_eq!(id, 0, "Identity must be element 0 in {}", name);

        let mut inv = vec![0usize; order];
        for a in 0..order {
            let mut found = false;
            for b in 0..order {
                if mul[a * order + b] == 0 && mul[b * order + a] == 0 {
                    inv[a] = b;
                    found = true;
                    break;
                }
            }
            assert!(found, "No inverse for {} in {}", a, name);
        }

        // Verify associativity on random sample or all triples for small order
        if order <= 64 {
            for a in 0..order {
                for b in 0..order {
                    let ab = mul[a * order + b];
                    for c in 0..order {
                        let lhs = mul[ab * order + c];
                        let bc = mul[b * order + c];
                        let rhs = mul[a * order + bc];
                        assert_eq!(lhs, rhs, "Non-associative in {}", name);
                    }
                }
            }
        }

        let mut is_abelian = true;
        'outer: for a in 0..order {
            for b in (a + 1)..order {
                if mul[a * order + b] != mul[b * order + a] {
                    is_abelian = false;
                    break 'outer;
                }
            }
        }

        Self {
            name,
            order,
            is_abelian,
            mul,
            inv,
            aut2: Vec::new(),
        }
    }

    #[inline(always)]
    pub fn m(&self, a: usize, b: usize) -> usize {
        self.mul[a * self.order + b]
    }

    /// Multiply two elements of F_2[G] represented as Vec<usize> supports (sorted, unique).
    pub fn alg_mul(&self, a: &[usize], b: &[usize]) -> Vec<usize> {
        let mut counts = vec![0u8; self.order];
        for &x in a {
            for &y in b {
                counts[self.m(x, y)] ^= 1;
            }
        }
        let mut out = Vec::new();
        for (g, &c) in counts.iter().enumerate() {
            if c != 0 {
                out.push(g);
            }
        }
        out
    }

    /// Involution bar(a) = sum g^{-1}
    pub fn alg_bar(&self, a: &[usize]) -> Vec<usize> {
        let mut out: Vec<usize> = a.iter().map(|&g| self.inv[g]).collect();
        out.sort_unstable();
        out
    }

    /// Add two elements in F_2[G]
    pub fn alg_add(&self, a: &[usize], b: &[usize]) -> Vec<usize> {
        let mut counts = vec![0u8; self.order];
        for &x in a { counts[x] ^= 1; }
        for &y in b { counts[y] ^= 1; }
        let mut out = Vec::new();
        for (g, &c) in counts.iter().enumerate() {
            if c != 0 { out.push(g); }
        }
        out
    }

    /// Check if x == bar(x) in F_2[G]
    pub fn alg_is_symmetric(&self, x: &[usize]) -> bool {
        let mut mark = vec![false; self.order];
        for &g in x { mark[g] = true; }
        for &g in x {
            if !mark[self.inv[g]] {
                return false;
            }
        }
        true
    }

    /// Direct product G1 x G2
    pub fn direct_product(g1: &Self, g2: &Self) -> Self {
        let n1 = g1.order;
        let n2 = g2.order;
        let order = n1 * n2;
        let mut mul = vec![0usize; order * order];
        for a1 in 0..n1 {
            for a2 in 0..n2 {
                let a = a1 * n2 + a2;
                for b1 in 0..n1 {
                    for b2 in 0..n2 {
                        let b = b1 * n2 + b2;
                        let c1 = g1.m(a1, b1);
                        let c2 = g2.m(a2, b2);
                        mul[a * order + b] = c1 * n2 + c2;
                    }
                }
            }
        }
        Self::from_mul_table(format!("{}x{}", g1.name, g2.name), order, mul)
    }

    /// Cyclic group Z_n
    pub fn cyclic(n: usize) -> Self {
        let mut mul = vec![0usize; n * n];
        for a in 0..n {
            for b in 0..n {
                mul[a * n + b] = (a + b) % n;
            }
        }
        let mut g = Self::from_mul_table(format!("Z{}", n), n, mul);
        // Find order-2 automorphisms x -> r*x with r^2 = 1 mod n, r != 1
        for r in 2..n {
            if (r * r) % n == 1 && gcd(r, n) == 1 {
                let aut: Vec<usize> = (0..n).map(|x| (r * x) % n).collect();
                g.aut2.push(aut);
            }
        }
        g
    }

    /// Abelian group Z_l x Z_m
    pub fn abelian2(l: usize, m: usize) -> Self {
        let mut g = Self::direct_product(&Self::cyclic(l), &Self::cyclic(m));
        g.name = format!("Z{}xZ{}", l, m);
        // Useful order-2 automorphisms:
        // (x, y) -> (-x, y), (x, -y), and if l==m: (y, x), (-y, -x)
        let mut auts: Vec<Vec<usize>> = Vec::new();
        let make_aut = |f: &dyn Fn(usize, usize) -> (usize, usize)| -> Vec<usize> {
            let mut v = vec![0usize; l * m];
            for x in 0..l {
                for y in 0..m {
                    let (nx, ny) = f(x, y);
                    v[x * m + y] = nx * m + ny;
                }
            }
            v
        };
        if l > 2 {
            auts.push(make_aut(&|x, y| ((l - x) % l, y)));
        }
        if m > 2 {
            auts.push(make_aut(&|x, y| (x, (m - y) % m)));
        }
        if l == m {
            auts.push(make_aut(&|x, y| (y, x)));
            if l > 2 {
                auts.push(make_aut(&|x, y| ((l - y) % l, (l - x) % l)));
            }
        }
        g.aut2 = auts;
        g
    }

    /// Abelian group Z_a x Z_b x Z_c
    pub fn abelian3(a: usize, b: usize, c: usize) -> Self {
        let ab = Self::abelian2(a, b);
        let mut g = Self::direct_product(&ab, &Self::cyclic(c));
        g.name = format!("Z{}xZ{}xZ{}", a, b, c);
        g
    }

    /// Dihedral group D_{2m} of order 2m: <r, s | r^m = s^2 = 1, srs = r^{-1}>
    /// Element (k, e) -> e*m + k where e in {0,1}, k in 0..m
    pub fn dihedral(m: usize) -> Self {
        let order = 2 * m;
        let mut mul = vec![0usize; order * order];
        for e1 in 0..2 {
            for k1 in 0..m {
                let a = e1 * m + k1;
                for e2 in 0..2 {
                    for k2 in 0..m {
                        let b = e2 * m + k2;
                        // (s^{e1} r^{k1}) (s^{e2} r^{k2})
                        // If e2 == 0: s^{e1} r^{k1 + k2}
                        // If e2 == 1: s^{e1} r^{k1} s r^{k2} = s^{e1+1} r^{-k1 + k2}
                        let ne = e1 ^ e2;
                        let nk = if e2 == 0 {
                            (k1 + k2) % m
                        } else {
                            (m + k2 - k1) % m
                        };
                        mul[a * order + b] = ne * m + nk;
                    }
                }
            }
        }
        Self::from_mul_table(format!("D{}", order), order, mul)
    }

    /// Dicyclic group Dic_m of order 4m: <a, x | a^{2m}=1, x^2=a^m, x^{-1}ax = a^{-1}>
    /// Elements: (e, k) = x^e a^k, e in {0,1}, k in 0..2m
    pub fn dicyclic(m: usize) -> Self {
        let two_m = 2 * m;
        let order = 4 * m;
        let mut mul = vec![0usize; order * order];
        for e1 in 0..2 {
            for k1 in 0..two_m {
                let u = e1 * two_m + k1;
                for e2 in 0..2 {
                    for k2 in 0..two_m {
                        let v = e2 * two_m + k2;
                        // (x^{e1} a^{k1})(x^{e2} a^{k2})
                        let (ne, nk) = if e2 == 0 {
                            (e1, (k1 + k2) % two_m)
                        } else {
                            // a^{k1} x = x a^{-k1}
                            // x^{e1} x a^{k2 - k1}
                            let mut k = (two_m + k2 - k1) % two_m;
                            if e1 == 1 {
                                // x^2 = a^m
                                k = (k + m) % two_m;
                                (0, k)
                            } else {
                                (1, k)
                            }
                        };
                        mul[u * order + v] = ne * two_m + nk;
                    }
                }
            }
        }
        Self::from_mul_table(format!("Dic{}", m), order, mul)
    }

    /// Semidirect product Z_m \rtimes_r Z_t where r^t = 1 mod m
    /// Elements: (j, i) = s^j a^i (j in 0..t, i in 0..m), with a s = s a^r -> s^{-1} a s = a^r
    pub fn semidirect_cyclic(m: usize, t: usize, r: usize) -> Self {
        // Check r^t == 1 mod m
        let mut p = 1usize;
        for _ in 0..t { p = (p * r) % m; }
        assert_eq!(p, 1, "r^t != 1 mod m");
        let order = m * t;
        let mut r_pow = vec![1usize; t];
        for j in 1..t { r_pow[j] = (r_pow[j - 1] * r) % m; }
        let mut mul = vec![0usize; order * order];
        for j1 in 0..t {
            for i1 in 0..m {
                let u = j1 * m + i1;
                for j2 in 0..t {
                    for i2 in 0..m {
                        let v = j2 * m + i2;
                        // (s^{j1} a^{i1})(s^{j2} a^{i2}) = s^{j1+j2} a^{i1 * r^{j2} + i2}
                        let nj = (j1 + j2) % t;
                        let ni = (i1 * r_pow[j2] + i2) % m;
                        mul[u * order + v] = nj * m + ni;
                    }
                }
            }
        }
        Self::from_mul_table(format!("Z{}x_{}Z{}", m, r, t), order, mul)
    }

    /// Symmetric group S_n (for n <= 5) or Alternating group A_n (even_only = true)
    pub fn symmetric(n: usize, even_only: bool) -> Self {
        let mut perms: Vec<Vec<usize>> = Vec::new();
        let mut cur: Vec<usize> = (0..n).collect();
        fn gen_perms(k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
            if k == cur.len() {
                out.push(cur.clone());
                return;
            }
            for i in k..cur.len() {
                cur.swap(k, i);
                gen_perms(k + 1, cur, out);
                cur.swap(k, i);
            }
        }
        gen_perms(0, &mut cur, &mut perms);
        if even_only {
            perms.retain(|p| {
                let mut inv = 0;
                for i in 0..n {
                    for j in (i + 1)..n {
                        if p[i] > p[j] { inv += 1; }
                    }
                }
                inv % 2 == 0
            });
        }
        // Ensure identity is index 0
        let id: Vec<usize> = (0..n).collect();
        let id_pos = perms.iter().position(|p| p == &id).unwrap();
        perms.swap(0, id_pos);

        let order = perms.len();
        let mut map = std::collections::HashMap::new();
        for (i, p) in perms.iter().enumerate() {
            map.insert(p.clone(), i);
        }
        let mut mul = vec![0usize; order * order];
        for i in 0..order {
            for j in 0..order {
                let comp: Vec<usize> = (0..n).map(|x| perms[i][perms[j][x]]).collect();
                mul[i * order + j] = map[&comp];
            }
        }
        let name = if even_only { format!("A{}", n) } else { format!("S{}", n) };
        Self::from_mul_table(name, order, mul)
    }

    /// GL(2, F_q) or SL(2, F_q) for prime q (e.g. q=3 -> GL=48, SL=24; q=5 -> SL=120)
    pub fn gl2_fp(q: usize, sl_only: bool) -> Self {
        let mut mats: Vec<[usize; 4]> = Vec::new();
        for a in 0..q {
            for b in 0..q {
                for c in 0..q {
                    for d in 0..q {
                        let det = (a * d + q * q - b * c) % q;
                        if (sl_only && det == 1) || (!sl_only && det != 0) {
                            mats.push([a, b, c, d]);
                        }
                    }
                }
            }
        }
        let id = [1, 0, 0, 1];
        let id_pos = mats.iter().position(|&m| m == id).unwrap();
        mats.swap(0, id_pos);
        let order = mats.len();
        let mut map = std::collections::HashMap::new();
        for (i, &m) in mats.iter().enumerate() { map.insert(m, i); }
        let mut mul = vec![0usize; order * order];
        for i in 0..order {
            let [a1, b1, c1, d1] = mats[i];
            for j in 0..order {
                let [a2, b2, c2, d2] = mats[j];
                let prod = [
                    (a1 * a2 + b1 * c2) % q,
                    (a1 * b2 + b1 * d2) % q,
                    (c1 * a2 + d1 * c2) % q,
                    (c1 * b2 + d1 * d2) % q,
                ];
                mul[i * order + j] = map[&prod];
            }
        }
        let name = if sl_only { format!("SL2_F{}", q) } else { format!("GL2_F{}", q) };
        Self::from_mul_table(name, order, mul)
    }

    /// PSL(2, F_q) = SL(2, F_q) / {+I, -I} for odd prime q (e.g. q=7 -> order 168, simple!)
    pub fn psl2_fp(q: usize) -> Self {
        let mut mats: Vec<[usize; 4]> = Vec::new();
        let canonical = |m: [usize; 4]| -> [usize; 4] {
            let neg = [(q - m[0]) % q, (q - m[1]) % q, (q - m[2]) % q, (q - m[3]) % q];
            if m < neg { m } else { neg }
        };
        let mut set = std::collections::HashSet::new();
        for a in 0..q {
            for b in 0..q {
                for c in 0..q {
                    for d in 0..q {
                        let det = (a * d + q * q - b * c) % q;
                        if det == 1 {
                            let cm = canonical([a, b, c, d]);
                            if set.insert(cm) {
                                mats.push(cm);
                            }
                        }
                    }
                }
            }
        }
        let id = canonical([1, 0, 0, 1]);
        let id_pos = mats.iter().position(|&m| m == id).unwrap();
        mats.swap(0, id_pos);
        let order = mats.len();
        let mut map = std::collections::HashMap::new();
        for (i, &m) in mats.iter().enumerate() { map.insert(m, i); }
        let mut mul = vec![0usize; order * order];
        for i in 0..order {
            let [a1, b1, c1, d1] = mats[i];
            for j in 0..order {
                let [a2, b2, c2, d2] = mats[j];
                let prod = canonical([
                    (a1 * a2 + b1 * c2) % q,
                    (a1 * b2 + b1 * d2) % q,
                    (c1 * a2 + d1 * c2) % q,
                    (c1 * b2 + d1 * d2) % q,
                ]);
                mul[i * order + j] = map[&prod];
            }
        }
        Self::from_mul_table(format!("PSL2_F{}", q), order, mul)
    }

    /// Heisenberg group over F_p (order p^3): upper triangular 3x3 with 1s on diag
    pub fn heisenberg(p: usize) -> Self {
        let order = p * p * p;
        let idx = |a: usize, b: usize, c: usize| -> usize { (a * p + b) * p + c };
        let mut mul = vec![0usize; order * order];
        for a1 in 0..p {
            for b1 in 0..p {
                for c1 in 0..p {
                    let u = idx(a1, b1, c1);
                    for a2 in 0..p {
                        for b2 in 0..p {
                            for c2 in 0..p {
                                let v = idx(a2, b2, c2);
                                let a = (a1 + a2) % p;
                                let b = (b1 + b2) % p;
                                let c = (c1 + c2 + a1 * b2) % p;
                                mul[u * order + v] = idx(a, b, c);
                            }
                        }
                    }
                }
            }
        }
        Self::from_mul_table(format!("Heis{}", p), order, mul)
    }

    /// Affine group AGL(1, F_{2^k}) = F_{2^k} \rtimes F_{2^k}^* (or subgroup of order d | 2^k-1)
    /// e.g. k=3 -> order 56 (Z_2^3 \rtimes Z_7); k=4, d=3 -> order 48; k=4, d=5 -> order 80
    pub fn agl_gf2k(k: usize, prim_poly: usize, sub_order: usize) -> Self {
        let q = 1usize << k;
        assert!((q - 1) % sub_order == 0);
        // Build GF(2^k) multiplication using primitive polynomial
        let gf_mul = |mut a: usize, mut b: usize| -> usize {
            let mut res = 0usize;
            while b != 0 {
                if (b & 1) != 0 { res ^= a; }
                a <<= 1;
                if (a & q) != 0 { a ^= prim_poly; }
                b >>= 1;
            }
            res
        };
        // Generator x = 2 of F_q^*
        let step = (q - 1) / sub_order;
        let mut gen = 1usize;
        for _ in 0..step { gen = gf_mul(gen, 2); }
        let mut mult_sub = vec![1usize; sub_order];
        for j in 1..sub_order {
            mult_sub[j] = gf_mul(mult_sub[j - 1], gen);
        }
        assert_eq!(gf_mul(mult_sub[sub_order - 1], gen), 1);

        let order = q * sub_order;
        let mut mul = vec![0usize; order * order];
        for j1 in 0..sub_order {
            let m1 = mult_sub[j1];
            for v1 in 0..q {
                let u = j1 * q + v1;
                for j2 in 0..sub_order {
                    for v2 in 0..q {
                        let v = j2 * q + v2;
                        // (x -> m1*x + v1) o (x -> m2*x + v2) = (m1*m2)*x + (m1*v2 ^ v1)
                        let nj = (j1 + j2) % sub_order;
                        let nv = gf_mul(m1, v2) ^ v1;
                        mul[u * order + v] = nj * q + nv;
                    }
                }
            }
        }
        Self::from_mul_table(format!("F2^{}xZ{}", k, sub_order), order, mul)
    }
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
