'use strict';

const LabPhysics = (() => {
  const B = 1.9895924;
  const lightMetersPerSecond = 299792458;
  const lightCmPerPs = lightMetersPerSecond * 1e-10;
  const revival = 1 / (2 * lightCmPerPs * B);
  const maxDelay = 2 * revival;
  const maxJ = 52;
  const energy = j => B * j * (j + 1);
  const gap = (j, step) => energy(j + step) - energy(j);
  const pumpFwhmSeconds = 60e-15;
  const anisotropyVolumeM3 = .71e-30; // Rounded from LeBlanc's 1064 nm measurement (2008).
  const hbar = 1.054571817e-34;
  const gaussianIntegralSeconds = pumpFwhmSeconds * Math.sqrt(Math.PI / (4 * Math.LN2));
  // P = (2π Δα_volume / ħc) ∫ I(t) dt. Convert the resulting W/m² to W/cm².
  const peakPumpIntensity = strength => strength * hbar * lightMetersPerSecond / (2 * Math.PI * anisotropyVolumeM3 * gaussianIntegralSeconds) / 1e4;

  // Induced-dipole interaction U(θ) = −¼E₀²(Δα cos²θ + α⊥), with E₀² = 2I/(cε₀) and α = 4πε₀α_volume.
  // This reduces to U = −2πIα_volume/c. Mean static polarizability 1.74 Å³ (11.736 a.u., Egan & Yang refractivity).
  const meanPolarizabilityA3 = 1.74;
  const anisotropyA3 = anisotropyVolumeM3 * 1e30;
  const perpendicularA3 = meanPolarizabilityA3 - anisotropyA3 / 3;
  const parallelA3 = perpendicularA3 + anisotropyA3;
  const joulesPerWavenumber = 6.62607015e-34 * lightMetersPerSecond * 100;
  function interaction(intensityWcm2) {
    const scale = 2 * Math.PI * intensityWcm2 * 1e4 * 1e-30 / lightMetersPerSecond / joulesPerWavenumber;
    return {
      parallel: -scale * parallelA3,
      perpendicular: -scale * perpendicularA3,
      depth: scale * anisotropyA3,
      at: theta => -scale * (anisotropyA3 * Math.cos(theta) ** 2 + perpendicularA3),
    };
  }
  const polarizability = { mean: meanPolarizabilityA3, anisotropy: anisotropyA3, perpendicular: perpendicularA3, parallel: parallelA3 };

  function populations(temperature) {
    const spinFractions = [2 / 3, 1 / 3];
    const partitions = [0, 0];
    // The jet cools rotations within each nuclear-spin species and conserves their totals.
    const weights = Array.from({ length: maxJ + 1 }, (_, j) => {
      const parity = j % 2;
      const relativeEnergy = energy(j) - energy(parity);
      const weight = (2 * j + 1) * Math.exp(-1.438776877 * relativeEnergy / temperature);
      partitions[parity] += weight;
      return weight;
    });
    return weights.map((weight, j) => {
      const parity = j % 2;
      return spinFractions[parity] * weight / partitions[parity];
    });
  }

  // cos(theta) connects |J,M> to |J-1,M> with this matrix element.
  function cosElement(j, m) {
    return j <= m ? 0 : Math.sqrt((j * j - m * m) / (4 * j * j - 1));
  }

  function kickState(initial, strength, diagonal, coupling, workspace) {
    const { real, imag, term, next } = workspace;
    real.fill(0);
    imag.fill(0);
    term.fill(0);
    next.fill(0);
    term[initial] = 1;
    real[initial] = 1;
    let current = term;
    let following = next;
    // Apply exp(iP cos² theta) to a basis state within one M and J-parity block.
    for (let power = 1; power <= 34; power++) {
      const factor = strength / power;
      const phase = power % 4 < 2 ? 1 : -1;
      const output = power % 2 ? imag : real;
      const low = Math.max(0, initial - power);
      const high = Math.min(current.length - 1, initial + power);
      for (let i = low; i <= high; i++) {
        const below = i > 0 && i > initial - power ? coupling[i - 1] * current[i - 1] : 0;
        const above = i + 1 < current.length && i < initial + power ? coupling[i] * current[i + 1] : 0;
        following[i] = (below + diagonal[i] * current[i] + above) * factor;
        output[i] += phase * following[i];
      }
      [current, following] = [following, current];
    }
  }

  function alignmentModel(thermal, strength) {
    if (strength === 0) return () => 1 / 3;
    const realBeats = new Float64Array(maxJ - 1);
    const imagBeats = new Float64Array(maxJ - 1);
    let stationary = 0;
    for (let m = 0; m <= maxJ; m++) {
      for (let parityOffset = 0; parityOffset < 2; parityOffset++) {
        const first = m + parityOffset;
        const count = Math.floor((maxJ - first) / 2) + 1;
        if (count < 1) continue;
        const diagonal = new Float64Array(count);
        const coupling = new Float64Array(count);
        for (let i = 0; i < count; i++) {
          const j = first + 2 * i;
          const lower = cosElement(j, m);
          const upper = cosElement(j + 1, m);
          diagonal[i] = lower ** 2 + upper ** 2;
          if (i + 1 < count) coupling[i] = upper * cosElement(j + 2, m);
        }
        const workspace = Object.fromEntries(['real', 'imag', 'term', 'next'].map(key => [key, new Float64Array(count)]));
        const { real, imag } = workspace;
        for (let start = 0; start < count; start++) {
          const j = first + 2 * start;
          const weight = thermal[j] * (m === 0 ? 1 : 2) / (2 * j + 1);
          if (weight < 1e-11) continue;
          kickState(start, strength, diagonal, coupling, workspace);
          for (let i = 0; i < count; i++) {
            stationary += weight * diagonal[i] * (real[i] ** 2 + imag[i] ** 2);
            if (i + 1 === count) continue;
            const coefficient = 2 * weight * coupling[i];
            realBeats[first + 2 * i] += coefficient * (real[i] * real[i + 1] + imag[i] * imag[i + 1]);
            imagBeats[first + 2 * i] += coefficient * (real[i] * imag[i + 1] - imag[i] * real[i + 1]);
          }
        }
      }
    }
    const angularFrequencies = realBeats.map((_, j) => 2 * Math.PI * lightCmPerPs * gap(j, 2));
    return delay => {
      let alignment = stationary;
      for (let j = 0; j < angularFrequencies.length; j++) {
        const angle = angularFrequencies[j] * delay;
        alignment += realBeats[j] * Math.cos(angle) + imagBeats[j] * Math.sin(angle);
      }
      return alignment;
    };
  }

  return { B, revival, maxDelay, energy, gap, populations, alignmentModel, peakPumpIntensity, interaction, polarizability };
})();
