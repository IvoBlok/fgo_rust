use itertools::Itertools;

mod atom_module;
use atom_module::Atom;


#[derive(Clone)]
struct Cluster {
    atoms: Vec<Atom>
}

impl Cluster {
    pub fn zero(number_of_atoms: usize) -> Self {

        let mut atoms = Vec::with_capacity(number_of_atoms);
        
        for _ in 0..number_of_atoms {
            atoms.push(Atom::zero());
        }

        Self { atoms: atoms }
    }

    pub fn random(number_of_atoms: usize, grid_spacing: f32) -> Self {

        let mut atoms = Vec::with_capacity(number_of_atoms);
        let spawning_radius = 0.4 * (number_of_atoms as f32).powf(0.33);
        
        for _ in 0..number_of_atoms {
            atoms.push(Atom::new_random_in_sphere(spawning_radius, grid_spacing));
        }

        Self { atoms: atoms }
    }

    pub fn total_potential(&self) -> f32 {
        let mut potential: f32 = 0.0;
        
        for combination in self.atoms.iter().combinations(2) {
            potential += Self::lennard_jones_potential(combination[0], combination[1]);
        }
        return potential;
    }

    pub fn atom_potential(&self, atom_index: usize, neighbours: &Vec<usize>) -> f32 {
        let mut potential: f32 = 0.0;

        for &index in neighbours.iter() {
            potential += Self::lennard_jones_potential(&self.atoms[atom_index], &self.atoms[index]);
        }

        return potential;
    }

    pub fn lennard_jones_potential(atom1: &Atom, atom2: &Atom) -> f32 {
        let distance = atom1.distance(atom2);
        return distance.powi(-6) * (distance.powi(-6) - 2.0);
    }

    pub fn lennard_jones_derivative(atom1: &Atom, atom2: &Atom) -> f32 {
        let distance = atom1.distance(atom2);
        return -12.0 * (distance.powi(-13) - distance.powi(-7));
    }

    pub fn gradient(&self) -> Vec<Atom> {
        let mut gradient: Vec<Atom> = Vec::new(); 
        gradient.reserve(self.atoms.len());

        for _ in 0..self.atoms.len() {
            gradient.push(Atom::zero());
        }

        for (i, atom1) in self.atoms.iter().enumerate() {
            for atom2 in &self.atoms[i+1..] {
                let distance = atom1.distance(atom2);
                
                let derivative = Self::lennard_jones_derivative(atom1, atom2);

                gradient[i] += derivative * (atom1 - atom2) / distance;
            }
        }

        return gradient;
    }

    pub fn get_neighbours(&self, atom_index: usize, cutoff_distance: f32) -> Vec<usize> {
        let mut neighbours: Vec<usize> = Vec::new();

        for (index, atom) in self.atoms.iter().enumerate() {
            if index != atom_index {
                if atom.squared_distance(&self.atoms[atom_index]) < cutoff_distance.powi(2) {
                    neighbours.push(index);
                }
            }
        }

        return neighbours;
    }

}



struct FGO {
    number_of_atoms: usize,
    grid_spacing: f32,
    cutoff_distance: f32,

    gradient_step_size: f32,
}

impl FGO {
    pub fn new(
        number_of_atoms: usize, 
        grid_spacing: f32, 
        cutoff_distance: f32,
        gradient_step_size: f32,
    ) -> Self {
        Self {
            number_of_atoms: number_of_atoms,
            grid_spacing: grid_spacing,
            cutoff_distance: cutoff_distance,
            gradient_step_size: gradient_step_size,
        }
    }

    pub fn run(&self) -> f32 {
        let mut cluster: Cluster = Cluster::random(self.number_of_atoms, self.grid_spacing);

        self.local_discrete_optimization(&mut cluster);
        self.local_real_optimization(&mut cluster);
        return cluster.total_potential();

        //let mut candidates = self.discrete_monte_carlo(&mut cluster, 1.0, -4.1, 1.25, 0.4, 2.5);
        //self.local_real_optimization(&mut candidates[0]);
        //return candidates[0].total_potential();
    }

    fn local_discrete_optimization(
        &self,
        cluster: &mut Cluster
    ) {
        let mut active_list: Vec<usize> = (0..cluster.atoms.len()).collect();

        while !active_list.is_empty() {
            active_list.retain(|&atom_index| {
                self.local_discrete_frozen_optimization(cluster, atom_index) > 0
            });
        }
    }

    fn local_discrete_frozen_optimization(
        &self,
        cluster: &mut Cluster, 
        free_atom: usize,
    ) -> i32 {
        let neighbours = cluster.get_neighbours(free_atom, self.cutoff_distance);

        let initial_potential = cluster.atom_potential(free_atom, &neighbours);
        
        let mut old_potential: f32 = initial_potential;
        let mut new_potential: f32;

        let mut steps_since_change = 0;
        let mut cur_axis = 0;

        let mut num_changes = 0;

        while steps_since_change < 3 {
            cur_axis = (cur_axis + 1) % 3;
            cluster.atoms[free_atom].vals[cur_axis] += self.grid_spacing;
            new_potential = cluster.atom_potential(free_atom, &neighbours);

            if new_potential < old_potential {
                old_potential = new_potential;
                steps_since_change = 0;
                num_changes += 1;
                continue;
            }

            cluster.atoms[free_atom].vals[cur_axis] -= 2.0 * self.grid_spacing;
            new_potential = cluster.atom_potential(free_atom, &neighbours);

            if new_potential < old_potential {
                old_potential = new_potential;
                steps_since_change = 0;
                num_changes += 1;
                continue;
            }

            cluster.atoms[free_atom].vals[cur_axis] += self.grid_spacing;
            steps_since_change += 1;
        }

        return num_changes;
    }

    fn discrete_monte_carlo(
        &self,
        cluster: &mut Cluster,
        active_energy: f32,
        target_energy: f32,
        target_sigma: f32,
        acceptance_energy: f32,
        convergence_factor: f32,
    ) -> Vec<Cluster> {
        let mut candidates: Vec<Cluster> = Vec::new();
        candidates.push(cluster.clone());

        let mut atom_active_weights: Vec<f32> = Vec::with_capacity(self.number_of_atoms);
        let mut atom_target_weights: Vec<f32> = Vec::with_capacity(self.number_of_atoms);

        let mut steps_since_change = 0;

        while steps_since_change < (convergence_factor * self.number_of_atoms as f32) as i32 {

            for atom_index in 0..self.number_of_atoms {
                let neighbours = cluster.get_neighbours(atom_index, self.cutoff_distance);
                let atom_energy = cluster.atom_potential(atom_index, &neighbours);

                atom_active_weights[atom_index] = (atom_energy / active_energy).exp();
                atom_target_weights[atom_index] = (0.5 * (atom_energy - target_energy).powi(2) / target_sigma.powi(2)).exp();
            }

            // TODO get random active and target atom index from distribution defined by the weights in the vectors
            let active_index = 0;
            let target_index = 0;
            
            // copy last modified cluster, to use as the starting point for this iteration
            candidates.push(candidates.last().cloned().unwrap());
            
            // move active atom to random point in neighbourhood of the target

            // locally optimize this single moved atom

            // accept the new cluster if either the total energy has decreased or if it is lucky (depending on how much worse the new cluster is)
            
        }

        return candidates;
    }

    fn local_real_optimization(
        &self, 
        cluster: &mut Cluster
    ) {

        let mut gradient_cluster1 = Cluster::zero(self.number_of_atoms);
        let mut gradient_cluster2 = Cluster::zero(self.number_of_atoms);

        for _ in 0..1000 {
            let gradient = cluster.gradient();

            for (i, atom) in cluster.atoms.iter().enumerate() {
                gradient_cluster1.atoms[i] = atom - &gradient[i] * self.gradient_step_size;
                gradient_cluster2.atoms[i] = atom - &gradient[i] * (2.0 * self.gradient_step_size);
            }

            let potential0 = cluster.total_potential();
            let potential1 = gradient_cluster1.total_potential();
            let potential2 = gradient_cluster2.total_potential();
            
            if (2.0 * potential2 - 4.0 * potential1 + 2.0 * potential0) == 0.0 {
                break;
            }

            let optimal_step_factor = -(potential2 - 4.0 * potential1 + 3.0 * potential0) / (2.0 * potential2 - 4.0 * potential1 + 2.0 * potential0);
active_index
            for (i, atom) in cluster.atoms.iter_mut().enumerate() {
                *atom += (optimal_step_factor * self.gradient_step_size) * &gradient[i];
            }
            
            //println!("real optimization: {:.5?}", cluster.total_potential());
            if (potential0 - cluster.total_potential()) < 0.00000001 {
                break;
            }
        }
    }

}


fn main() {
    for i in 2..50 {
        let fgo = FGO::new(i, 0.01, 2.1, 0.001);
        let potential = fgo.run();
        println!("Energy for cluster of {i} atoms: {:.3?}", potential);
    }
}   