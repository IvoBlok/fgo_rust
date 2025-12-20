use std::ops;
use rand::Rng;

#[derive(Clone, Copy)]
pub struct Atom {
    pub vals: [f32; 3],
}

impl Atom {
    pub fn zero() -> Self {
        return Self {
            vals: [0.0, 0.0, 0.0]
        };
    }

    pub fn new_random_in_sphere(radius: f32, grid_spacing: f32) -> Self {
        let mut rng = rand::rng();

        // Generate random point in sphere using spherical coordinates
        let u = rng.random::<f32>();
        let r = radius * u.cbrt(); // cube root for uniform distribution
        let theta = rng.random_range(0.0..=2.0 * std::f32::consts::PI);
        let phi = rng.random_range(0.0..=std::f32::consts::PI);
        
        let x = r * phi.sin() * theta.cos();
        let y = r * phi.sin() * theta.sin(); 
        let z = r * phi.cos();
        
        // Round to nearest multiple of grid_spacing
        let round_to_grid = |val: f32| (val / grid_spacing).round() * grid_spacing;
        
        return Self {
            vals: [
                round_to_grid(x),
                round_to_grid(y),
                round_to_grid(z)
            ]
        };
    }

    pub fn squared_distance(&self, other: &Atom) -> f32 {
        let difference = self - other; 

        return difference.vals[0].powi(2) + difference.vals[1].powi(2) + difference.vals[2].powi(2);
    }

    pub fn distance(&self, other: &Atom) -> f32 {
        return self.squared_distance(other).sqrt();
    }

}


impl ops::Add<Atom> for Atom {
    type Output = Atom;

    fn add(self, _rhs: Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] + _rhs.vals[0], self.vals[1] + _rhs.vals[1], self.vals[2] + _rhs.vals[2]] };
    }
}

impl ops::Add<&Atom> for &Atom {
    type Output = Atom;

    fn add(self, _rhs: &Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] + _rhs.vals[0], self.vals[1] + _rhs.vals[1], self.vals[2] + _rhs.vals[2]] };
    }
}

impl ops::Add<Atom> for &Atom {
    type Output = Atom;

    fn add(self, _rhs: Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] + _rhs.vals[0], self.vals[1] + _rhs.vals[1], self.vals[2] + _rhs.vals[2]] };
    }
}

impl ops::Add<&Atom> for Atom {
    type Output = Atom;

    fn add(self, _rhs: &Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] + _rhs.vals[0], self.vals[1] + _rhs.vals[1], self.vals[2] + _rhs.vals[2]] };
    }
}

impl ops::AddAssign for Atom {
    fn add_assign(&mut self, _rhs: Self) {
        self.vals[0] += _rhs.vals[0];
        self.vals[1] += _rhs.vals[1];
        self.vals[2] += _rhs.vals[2];
    }
}

impl ops::AddAssign<&Atom> for Atom {
    fn add_assign(&mut self, _rhs: &Atom) {
        self.vals[0] += _rhs.vals[0];
        self.vals[1] += _rhs.vals[1];
        self.vals[2] += _rhs.vals[2];
    }
}


impl ops::Sub<Atom> for Atom {
    type Output = Atom;

    fn sub(self, _rhs: Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] - _rhs.vals[0], self.vals[1] - _rhs.vals[1], self.vals[2] - _rhs.vals[2]] };
    }
}

impl ops::Sub<&Atom> for &Atom {
    type Output = Atom;

    fn sub(self, _rhs: &Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] - _rhs.vals[0], self.vals[1] - _rhs.vals[1], self.vals[2] - _rhs.vals[2]] };
    }
}

impl ops::Sub<Atom> for &Atom {
    type Output = Atom;

    fn sub(self, _rhs: Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] - _rhs.vals[0], self.vals[1] - _rhs.vals[1], self.vals[2] - _rhs.vals[2]] };
    }
}

impl ops::Sub<&Atom> for Atom {
    type Output = Atom;

    fn sub(self, _rhs: &Atom) -> Self::Output {
        return Atom { vals: [self.vals[0] - _rhs.vals[0], self.vals[1] - _rhs.vals[1], self.vals[2] - _rhs.vals[2]] };
    }
}

impl ops::SubAssign for Atom {
    fn sub_assign(&mut self, _rhs: Self) {
        *self = Self { vals: [self.vals[0] - _rhs.vals[0], self.vals[1] - _rhs.vals[1], self.vals[2] - _rhs.vals[2]] }
    }
}


impl ops::Div<f32> for Atom {
    type Output = Atom;

    fn div(self, _rhs: f32) -> Self::Output {
        return Atom { vals: [self.vals[0] / _rhs, self.vals[1] / _rhs, self.vals[2] / _rhs] };
    }
} 

impl ops::Div<Atom> for f32 {
    type Output = Atom;

    fn div(self, _rhs: Atom) -> Self::Output {
        return Atom { vals: [self / _rhs.vals[0], self / _rhs.vals[1], self / _rhs.vals[2]] };
    }
} 


impl ops::Mul<f32> for Atom {
    type Output = Atom;

    fn mul(self, _rhs: f32) -> Self::Output {
        return Atom { vals: [self.vals[0] * _rhs, self.vals[1] * _rhs, self.vals[2] * _rhs] };
    }
} 

impl ops::Mul<f32> for &Atom {
    type Output = Atom;

    fn mul(self, _rhs: f32) -> Self::Output {
        return Atom { vals: [self.vals[0] * _rhs, self.vals[1] * _rhs, self.vals[2] * _rhs] };
    }
} 

impl ops::Mul<Atom> for f32 {
    type Output = Atom;

    fn mul(self, _rhs: Atom) -> Self::Output {
        return Atom { vals: [self * _rhs.vals[0], self * _rhs.vals[1], self * _rhs.vals[2]] };
    }
} 

impl ops::Mul<&Atom> for f32 {
    type Output = Atom;

    fn mul(self, _rhs: &Atom) -> Self::Output {
        return Atom { vals: [self * _rhs.vals[0], self * _rhs.vals[1], self * _rhs.vals[2]] };
    }
} 
