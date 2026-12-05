use std::cmp::Ordering;

/// Signed arbitrary-precision integer used only by the exact SNF fallback path.
///
/// Magnitude is stored in little-endian base-`2^32` limbs with no trailing zero limbs.
/// Zero is uniquely represented as `neg == false` and `limbs.is_empty()`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct BigInt {
    neg: bool,
    limbs: Vec<u32>,
}

impl BigInt {
    pub(super) const ZERO: Self = Self {
        neg: false,
        limbs: Vec::new(),
    };

    pub(super) fn one() -> Self {
        Self {
            neg: false,
            limbs: vec![1],
        }
    }

    pub(super) fn from_i32(v: i32) -> Self {
        let mag = v.unsigned_abs();
        if mag == 0 {
            Self::ZERO
        } else {
            Self {
                neg: v < 0,
                limbs: vec![mag],
            }
        }
    }

    #[cfg(test)]
    pub(super) fn from_i64(v: i64) -> Self {
        let mag = v.unsigned_abs();
        let limbs = u64_to_limbs(mag);
        Self {
            neg: v < 0 && !limbs.is_empty(),
            limbs,
        }
    }

    #[cfg(test)]
    pub(super) fn from_i128(v: i128) -> Self {
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag != 0 {
            limbs.push(mag as u32);
            mag >>= 32;
        }
        Self {
            neg: v < 0 && !limbs.is_empty(),
            limbs,
        }
    }

    pub(super) fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub(super) fn is_neg(&self) -> bool {
        self.neg
    }

    pub(super) fn is_one(&self) -> bool {
        !self.neg && self.limbs.len() == 1 && self.limbs[0] == 1
    }

    pub(super) fn neg_assign(&mut self) {
        if !self.limbs.is_empty() {
            self.neg = !self.neg;
        }
    }

    pub(super) fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub(super) fn try_to_i32(&self) -> Option<i32> {
        match self.limbs.as_slice() {
            [] => Some(0),
            &[mag] => {
                if !self.neg {
                    i32::try_from(mag).ok()
                } else if mag == (i32::MIN as u32) {
                    Some(i32::MIN)
                } else if mag < (i32::MIN as u32) {
                    Some(-(mag as i32))
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    pub(super) fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let limbs = add_mag(&self.limbs, &other.limbs);
            Self {
                neg: self.neg && !limbs.is_empty(),
                limbs,
            }
        } else {
            match cmp_mag(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::ZERO,
                Ordering::Greater => Self {
                    neg: self.neg,
                    limbs: sub_mag(&self.limbs, &other.limbs),
                },
                Ordering::Less => Self {
                    neg: other.neg,
                    limbs: sub_mag(&other.limbs, &self.limbs),
                },
            }
        }
    }

    pub(super) fn sub(&self, other: &Self) -> Self {
        if self.neg != other.neg {
            let limbs = add_mag(&self.limbs, &other.limbs);
            Self {
                neg: self.neg && !limbs.is_empty(),
                limbs,
            }
        } else {
            match cmp_mag(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::ZERO,
                Ordering::Greater => Self {
                    neg: self.neg,
                    limbs: sub_mag(&self.limbs, &other.limbs),
                },
                Ordering::Less => Self {
                    neg: !self.neg,
                    limbs: sub_mag(&other.limbs, &self.limbs),
                },
            }
        }
    }

    pub(super) fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::ZERO;
        }
        let limbs = mul_mag(&self.limbs, &other.limbs);
        Self {
            neg: self.neg != other.neg,
            limbs,
        }
    }

    pub(super) fn mul_u32(&self, k: u32) -> Self {
        if self.is_zero() || k == 0 {
            return Self::ZERO;
        }
        let mut limbs = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        let k64 = u64::from(k);
        for &a in &self.limbs {
            let prod = u64::from(a) * k64 + carry;
            limbs.push(prod as u32);
            carry = prod >> 32;
        }
        if carry != 0 {
            limbs.push(carry as u32);
        }
        Self {
            neg: self.neg,
            limbs,
        }
    }

    /// `self -= k * b`
    pub(super) fn sub_mul_assign(&mut self, k: &Self, b: &Self) {
        if k.is_zero() || b.is_zero() {
            return;
        }
        let prod = k.mul(b);
        *self = self.sub(&prod);
    }

    /// `self += k * b`
    pub(super) fn add_mul_assign(&mut self, k: &Self, b: &Self) {
        if k.is_zero() || b.is_zero() {
            return;
        }
        let prod = k.mul(b);
        *self = self.add(&prod);
    }

    /// Truncating division and remainder: `self == q * other + r`, with `r` taking the sign of
    /// `self` and `|r| < |other|`.
    pub(super) fn div_rem(&self, other: &Self) -> (Self, Self) {
        assert!(!other.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return (Self::ZERO, Self::ZERO);
        }
        let (q_limbs, r_limbs) = div_rem_mag(&self.limbs, &other.limbs);
        let q = Self {
            neg: (self.neg != other.neg) && !q_limbs.is_empty(),
            limbs: q_limbs,
        };
        let r = Self {
            neg: self.neg && !r_limbs.is_empty(),
            limbs: r_limbs,
        };
        (q, r)
    }

    /// Exact division asserting zero remainder.
    pub(super) fn div_exact(&self, other: &Self) -> Self {
        let (q, r) = self.div_rem(other);
        debug_assert!(r.is_zero(), "expected exact division");
        q
    }

    /// Nearest integer to `self / other` (ties round away from zero), guaranteeing
    /// `2 * |self - q * other| <= |other|`.
    pub(super) fn round_div(&self, other: &Self) -> Self {
        assert!(!other.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return Self::ZERO;
        }
        let (mut q_limbs, r_limbs) = div_rem_mag(&self.limbs, &other.limbs);
        let twice_r = add_mag(&r_limbs, &r_limbs);
        if cmp_mag(&twice_r, &other.limbs) != Ordering::Less {
            inc_mag(&mut q_limbs);
        }
        Self {
            neg: (self.neg != other.neg) && !q_limbs.is_empty(),
            limbs: q_limbs,
        }
    }

    pub(super) fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y);
            x = y;
            y = r;
        }
        x
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.neg, other.neg) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => cmp_mag(&self.limbs, &other.limbs),
            (true, true) => cmp_mag(&other.limbs, &self.limbs),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn trim(limbs: &mut Vec<u32>) {
    while limbs.last() == Some(&0) {
        limbs.pop();
    }
}

fn u64_to_limbs(v: u64) -> Vec<u32> {
    if v == 0 {
        Vec::new()
    } else if v <= u64::from(u32::MAX) {
        vec![v as u32]
    } else {
        vec![v as u32, (v >> 32) as u32]
    }
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    a.len().cmp(&b.len()).then_with(|| {
        for i in (0..a.len()).rev() {
            let ord = a[i].cmp(&b[i]);
            if ord != Ordering::Equal {
                return ord;
            }
        }
        Ordering::Equal
    })
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len + 1);
    let mut carry = 0u64;
    for i in 0..len {
        let av = u64::from(a.get(i).copied().unwrap_or(0));
        let bv = u64::from(b.get(i).copied().unwrap_or(0));
        let sum = av + bv + carry;
        out.push(sum as u32);
        carry = sum >> 32;
    }
    if carry != 0 {
        out.push(carry as u32);
    }
    out
}

fn inc_mag(a: &mut Vec<u32>) {
    let mut carry = 1u64;
    for limb in a.iter_mut() {
        let sum = u64::from(*limb) + carry;
        *limb = sum as u32;
        carry = sum >> 32;
        if carry == 0 {
            return;
        }
    }
    if carry != 0 {
        a.push(carry as u32);
    }
}

/// Requires `a >= b`.
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for (i, &ai) in a.iter().enumerate() {
        let av = i64::from(ai);
        let bv = i64::from(b.get(i).copied().unwrap_or(0));
        let diff = av - bv - borrow;
        if diff < 0 {
            out.push((diff + (1i64 << 32)) as u32);
            borrow = 1;
        } else {
            out.push(diff as u32);
            borrow = 0;
        }
    }
    debug_assert_eq!(borrow, 0);
    trim(&mut out);
    out
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = vec![0u32; a.len() + b.len()];
    for (i, &ai) in a.iter().enumerate() {
        let ai64 = u64::from(ai);
        let mut carry = 0u64;
        for (j, &bj) in b.iter().enumerate() {
            let acc = ai64 * u64::from(bj) + u64::from(out[i + j]) + carry;
            out[i + j] = acc as u32;
            carry = acc >> 32;
        }
        out[i + b.len()] = carry as u32;
    }
    trim(&mut out);
    out
}

/// Unsigned multi-limb division via Knuth Algorithm D in base `2^32`.
fn div_rem_mag(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
    debug_assert!(!b.is_empty());
    match cmp_mag(a, b) {
        Ordering::Less => return (Vec::new(), a.to_vec()),
        Ordering::Equal => return (vec![1], Vec::new()),
        Ordering::Greater => {}
    }

    if b.len() == 1 {
        let d = u64::from(b[0]);
        let mut q = vec![0u32; a.len()];
        let mut rem = 0u64;
        for i in (0..a.len()).rev() {
            let cur = (rem << 32) | u64::from(a[i]);
            q[i] = (cur / d) as u32;
            rem = cur % d;
        }
        trim(&mut q);
        let r = if rem == 0 {
            Vec::new()
        } else {
            vec![rem as u32]
        };
        return (q, r);
    }

    if a.len() == 2 && b.len() == 2 {
        let av = u64::from(a[0]) | (u64::from(a[1]) << 32);
        let bv = u64::from(b[0]) | (u64::from(b[1]) << 32);
        return (u64_to_limbs(av / bv), u64_to_limbs(av % bv));
    }

    let n = b.len();
    let m = a.len() - n;
    let shift = b[n - 1].leading_zeros();

    let mut v = vec![0u32; n];
    let mut u = vec![0u32; m + n + 1];
    if shift == 0 {
        v.copy_from_slice(b);
        u[..a.len()].copy_from_slice(a);
    } else {
        let rshift = 32 - shift;
        let mut carry = 0u32;
        for i in 0..n {
            v[i] = (b[i] << shift) | carry;
            carry = b[i] >> rshift;
        }
        let mut carry = 0u32;
        for i in 0..a.len() {
            u[i] = (a[i] << shift) | carry;
            carry = a[i] >> rshift;
        }
        u[a.len()] = carry;
    }

    let vn1 = u64::from(v[n - 1]);
    let vn2 = u64::from(v[n - 2]);
    let base: u64 = 1u64 << 32;
    let mut q = vec![0u32; m + 1];

    for j in (0..=m).rev() {
        let num = (u64::from(u[j + n]) << 32) | u64::from(u[j + n - 1]);
        let mut qhat = num / vn1;
        let mut rhat = num % vn1;
        while qhat >= base || qhat * vn2 > (rhat << 32) + u64::from(u[j + n - 2]) {
            qhat -= 1;
            rhat += vn1;
            if rhat >= base {
                break;
            }
        }

        let mut mul_carry = 0u64;
        let mut borrow = 0i64;
        for i in 0..n {
            let p = qhat * u64::from(v[i]) + mul_carry;
            mul_carry = p >> 32;
            let p_lo = p as u32;
            let diff = i64::from(u[j + i]) - i64::from(p_lo) - borrow;
            if diff < 0 {
                u[j + i] = (diff + (base as i64)) as u32;
                borrow = 1;
            } else {
                u[j + i] = diff as u32;
                borrow = 0;
            }
        }
        let diff = i64::from(u[j + n]) - (mul_carry as i64) - borrow;
        if diff < 0 {
            qhat -= 1;
            let mut add_carry = 0u64;
            for i in 0..n {
                let sum = u64::from(u[j + i]) + u64::from(v[i]) + add_carry;
                u[j + i] = sum as u32;
                add_carry = sum >> 32;
            }
            let top = diff + (add_carry as i64);
            debug_assert!(top >= 0);
            u[j + n] = top as u32;
        } else {
            u[j + n] = diff as u32;
        }

        q[j] = qhat as u32;
    }

    let mut r = vec![0u32; n];
    if shift == 0 {
        r.copy_from_slice(&u[..n]);
    } else {
        let lshift = 32 - shift;
        let mut carry = 0u32;
        for i in (0..n).rev() {
            r[i] = (u[i] >> shift) | carry;
            carry = u[i] << lshift;
        }
    }
    trim(&mut q);
    trim(&mut r);
    (q, r)
}

#[cfg(test)]
mod tests {
    use rand::rngs::StdRng;
    use rand::{RngExt, SeedableRng};

    use super::{BigInt, div_rem_mag, mul_mag};

    #[test]
    fn test_bigint_i32_boundaries() {
        for v in [0, 1, -1, i32::MAX, i32::MIN] {
            assert_eq!(BigInt::from_i32(v).try_to_i32(), Some(v));
        }
        assert_eq!(BigInt::from_i64(i64::from(i32::MAX) + 1).try_to_i32(), None);
        assert_eq!(BigInt::from_i64(i64::from(i32::MIN) - 1).try_to_i32(), None);
    }

    #[test]
    fn test_bigint_arithmetic_against_i128() {
        let mut rng = StdRng::seed_from_u64(0xbeef_1234);
        let edge_vals: [i128; 10] = [
            0,
            1,
            -1,
            i32::MAX as i128,
            i32::MIN as i128,
            i64::MAX as i128,
            i64::MIN as i128,
            (1i128 << 96) - 1,
            -(1i128 << 96),
            i128::MAX / 4,
        ];
        for &a in &edge_vals {
            for &b in &edge_vals {
                let ba = BigInt::from_i128(a);
                let bb = BigInt::from_i128(b);
                assert_eq!(ba.cmp(&bb), a.cmp(&b));
                assert_eq!(ba.add(&bb), BigInt::from_i128(a + b));
                assert_eq!(ba.sub(&bb), BigInt::from_i128(a - b));
                if let Some(p) = a.checked_mul(b) {
                    assert_eq!(ba.mul(&bb), BigInt::from_i128(p));
                }
                if b != 0 {
                    let (q, r) = ba.div_rem(&bb);
                    assert_eq!(q, BigInt::from_i128(a / b));
                    assert_eq!(r, BigInt::from_i128(a % b));
                    let rq = ba.round_div(&bb);
                    let rem = ba.sub(&rq.mul(&bb));
                    assert!(rem.abs().mul_u32(2) <= bb.abs());
                }
            }
        }

        // Random multi-limb tests including Knuth D add-back stress
        for _ in 0..2000 {
            let len_b = rng.random_range(1..=5);
            let len_a = rng.random_range(len_b..=len_b + 5);
            let mut a: Vec<u32> = (0..len_a).map(|_| rng.random::<u32>()).collect();
            let mut b: Vec<u32> = (0..len_b).map(|_| rng.random::<u32>()).collect();
            if b.last() == Some(&0) {
                *b.last_mut().unwrap() = 1;
            }
            while a.last() == Some(&0) {
                a.pop();
            }
            let (q, r) = div_rem_mag(&a, &b);
            let qb = if q.is_empty() {
                Vec::new()
            } else {
                mul_mag(&q, &b)
            };
            let recomposed = BigInt {
                neg: false,
                limbs: qb,
            }
            .add(&BigInt {
                neg: false,
                limbs: r.clone(),
            });
            assert_eq!(
                recomposed,
                BigInt {
                    neg: false,
                    limbs: a
                }
            );
            assert!(
                BigInt {
                    neg: false,
                    limbs: r
                } < BigInt {
                    neg: false,
                    limbs: b
                }
            );
        }

        // Classic Knuth Algorithm D add-back trigger
        let a = vec![0u32, 0, 0x7fff_ffff, 0x7fff_ffff];
        let b = vec![0xffff_ffffu32, 0xffff_ffff, 0x8000_0000];
        let (q, r) = div_rem_mag(&a, &b);
        let recomposed = BigInt {
            neg: false,
            limbs: mul_mag(&q, &b),
        }
        .add(&BigInt {
            neg: false,
            limbs: r.clone(),
        });
        assert_eq!(
            recomposed,
            BigInt {
                neg: false,
                limbs: a
            }
        );
        assert!(
            BigInt {
                neg: false,
                limbs: r
            } < BigInt {
                neg: false,
                limbs: b
            }
        );
    }
}
