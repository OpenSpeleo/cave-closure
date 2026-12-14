//! COMP32 arithmetic. Polar records stay in feet and degrees until reporting.
use crate::{Error, Point, finite, invalid, loop_closure::horizontal_length};

pub(super) const METRES_PER_FOOT: f64 = 0.3048;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Polar {
    pub bearing: f64,
    pub length: f64,
    pub dip: f64,
}

impl Polar {
    pub fn reverse(self) -> Self {
        Self {
            bearing: if self.bearing < 180.0 {
                self.bearing + 180.0
            } else {
                self.bearing - 180.0
            },
            length: self.length,
            dip: -self.dip,
        }
    }
    pub fn checked(self) -> Result<Self, Error> {
        if finite([self.bearing, self.length, self.dip]) {
            Ok(self)
        } else {
            Err(Error::Numerical("nonfinite COMPASS polar record".into()))
        }
    }
}

pub(super) fn inclination(length: f64, up: f64, original: Option<f64>) -> Result<f64, Error> {
    if let Some(dip) = original {
        if !(-90.0..=90.0).contains(&dip) {
            return Err(invalid(
                "COMPASS inclination must be between -90 and 90 degrees",
            ));
        }
        // Accept either projection order when a caller converted a survey from feet.
        let sine = dip.to_radians().sin();
        // Independently rounded degree conversion or sin can put an exact
        // analytical vertical (e.g. sin 30°) one binary64 neighbor away.
        let agrees = |v: f64| {
            up == v || (v.is_finite() && v != 0.0 && (up == v.next_up() || up == v.next_down()))
        };
        let feet = length / METRES_PER_FOOT;
        let from_feet = [feet, feet.next_up(), feet.next_down()]
            .into_iter()
            .any(|ft| ft * METRES_PER_FOOT == length && agrees(ft * sine * METRES_PER_FOOT));
        if !agrees(length * sine) && !from_feet {
            return Err(invalid(
                "COMPASS inclination disagrees with vertical displacement",
            ));
        }
        return Ok(dip);
    }
    if length == 0.0 {
        return Ok(0.0);
    }
    if up.abs() == length {
        return Ok(90.0_f64.copysign(up));
    }
    let h = horizontal_length(length, up);
    let angle = if h.is_finite() && h > 0.0 && (h * h).is_normal() {
        up.atan2(h)
    } else {
        // A representable length need not have a representable square.
        let ratio = up / length;
        ratio.atan2((((length - up.abs()) / length) * (1.0 + ratio.abs())).sqrt())
    };
    Ok(angle.to_degrees())
}

// The original FCOS and FSIN wrappers return zero on an x87 range failure.
fn bearing_components(degrees: f64) -> (f64, f64) {
    let angle = degrees.to_radians();
    if angle.abs() >= (1_u64 << 63) as f64 {
        (0., 0.)
    } else {
        (angle.sin(), angle.cos())
    }
}

pub(super) fn forward(shot: Polar) -> Point {
    let (sine, cosine) = bearing_components(shot.bearing);
    let dip = shot.dip.to_radians();
    let horizontal = shot.length * dip.cos();
    [
        horizontal * sine,
        horizontal * cosine,
        shot.length * dip.sin(),
    ]
}

fn radius(a: f64, b: f64) -> f64 {
    let q = a * a + b * b;
    if q.is_normal() { q.sqrt() } else { a.hypot(b) }
}

pub(super) fn inverse([east, mut north, up]: Point) -> Polar {
    // The original applies this even to a fixed root at the origin.
    if north == 0.0 {
        north = 9.9e-99;
    }
    let horizontal = radius(east, north);
    let mut bearing = east.atan2(north).to_degrees();
    if bearing < 0.0 {
        bearing += 360.0;
    }
    Polar {
        bearing,
        length: radius(horizontal, up),
        dip: if horizontal == 0.0 {
            90.0
        } else {
            up.atan2(horizontal).to_degrees()
        },
    }
}

pub(super) fn correct(shot: Polar, error: Point, denominator: f64, sign: f64) -> Polar {
    let weight = -sign * shot.length / denominator;
    let v = forward(shot);
    inverse(std::array::from_fn(|axis| v[axis] + weight * error[axis]))
}

// These three slots are in the order of the driver's final addition.
// The angular layout is specific to COMP32. Reducing it to one per-leg
// variance changes the sequence of rounded additions on almost tied loops.
pub(super) fn variance(slots: &mut Point, shot: Polar, [sl, sa, si]: [f64; 3]) {
    if shot.length == 0.0 {
        return;
    }
    let [east, north, up] = forward(shot);
    let (sine, cosine) = bearing_components(shot.bearing);
    let h = shot.length * shot.dip.to_radians().cos();
    let sa = sa.to_radians();
    let si = si.to_radians();
    let square = |x: f64| x * x;
    let length_term = |x: f64| {
        let product = sl * x;
        square(if product.is_normal() {
            product / shot.length
        } else {
            sl * (x / shot.length)
        })
    };
    slots[0] = slots[0] + length_term(east) + square(east * sa) + square(up * cosine * si);
    slots[1] = slots[1] + length_term(north) + square(north * sa) + square(up * sine * si);
    slots[2] = slots[2] + length_term(up) + square(h * si);
}
