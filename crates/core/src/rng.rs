//! Random streams.
//!
//! Every chain draws from its own set of ChaCha20 streams, all derived from one seed: one for
//! the world-level steps, one for the starting values, and one for each country.  A country's
//! update uses only its own stream, so a chain's draws are the same whatever the number of
//! threads that update the countries.

use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;

/// The generator of every stream.
pub type Stream = ChaCha20Rng;

/// What a stream is for, within a chain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Slot {
    /// the world-level steps (Delta, k, z, omega, the lambdas)
    World,
    /// the starting values
    Init,
    /// the updates of one country (0-based index in the run)
    Country(usize),
    /// the populations added after the world fit (`run.e0.mcmc.extra`)
    Extra,
    /// a prediction
    Predict,
}

/// A stream for `slot` of chain `chain` (0-based), from the run's seed.  Streams of different
/// chains or slots are independent ChaCha20 streams with the same key.
pub fn stream(seed: u64, chain: usize, slot: Slot) -> Stream {
    let mut rng = ChaCha20Rng::seed_from_u64(seed);
    let s: u64 = match slot {
        Slot::World => 0,
        Slot::Init => 1,
        Slot::Extra => (1 << 39) + 1,
        Slot::Predict => (1 << 39) + 2,
        Slot::Country(c) => 2 + c as u64,
    };
    assert!(
        chain < (1 << 24) && s < (1 << 40),
        "too many chains or countries"
    );
    rng.set_stream(((chain as u64) << 40) | s);
    rng
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::Rng;

    #[test]
    fn streams_differ_and_repeat() {
        let a: u64 = stream(7, 0, Slot::World).random();
        let b: u64 = stream(7, 0, Slot::Country(0)).random();
        let c: u64 = stream(7, 1, Slot::World).random();
        let a2: u64 = stream(7, 0, Slot::World).random();
        assert_ne!(a, b);
        assert_ne!(a, c);
        assert_eq!(a, a2);
    }
}
