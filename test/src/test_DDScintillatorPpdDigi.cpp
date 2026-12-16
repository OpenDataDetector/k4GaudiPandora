/*
 * Copyright (c) 2020-2024 Key4hep-Project.
 *
 * This file is part of Key4hep.
 * See https://key4hep.github.io/key4hep-doc/ for further info.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
// Regression test for DDScintillatorPpdDigi at the edges of the SiPM response.
// With 400 pixels and 10 photoelectrons per MIP, the fraction of fired pixels rounds to 1.0 above about 683 MIP.
// CLHEP::RandBinomial returns -1 for p >= 1 (and for p <= 0), so such a hit came back with negative energy and was lost.
// Checks: the digitised energy is finite and not negative for zero, tiny and very large deposits; it is positive from
// 3 MIP up; its mean does not decrease with the deposit; and at full occupancy it equals the unfolded plateau.

#include "DDScintillatorPpdDigi.h"

#include "CLHEP/Random/MTwistEngine.h"

#include <cmath>
#include <cstdio>

namespace {
void configure(DDScintillatorPpdDigi& digi, float misCalib) {
  digi.setPEperMIP(10.f); // HCAL_PPD_PE_per_MIP of the ODD settings (k4ODD options/ODDreconstruction.py)
  digi.setCalibMIP(1.f);  // energies below are in MIPs
  digi.setNPix(400);      // HCAL_PPD_N_Pixels
  digi.setRandomMisCalibNPix(misCalib);
}
} // namespace

int main() {
  int failures = 0;
  // Unfolded value at full occupancy with the linear continuation above r = 0.95 and no miscalibration:
  // Npe = (Npix - r Npix) / (1 - r) - Npix ln(1 - r) = Npix (1 - ln 0.05) = 1598.29 PE = 159.829 MIP.
  const float plateau = 400.f * (1.f - std::log(0.05f)) / 10.f;

  // 1. No miscalibration: exact plateau, mean not decreasing, no negative or non-finite values.
  {
    DDScintillatorPpdDigi digi;
    configure(digi, 0.f);
    CLHEP::MTwistEngine engine(12345);
    float previousMean = 0.f;
    const float deposits[] = {0.f, 1e-7f, 1.f, 10.f, 50.f, 100.f, 300.f, 600.f, 683.f, 700.f, 1000.f, 5000.f, 1e5f};
    for (float deposit : deposits) {
      double sum = 0;
      const int n = 200;
      for (int i = 0; i < n; ++i) {
        const float e = digi.getDigitisedEnergy(deposit, engine);
        // Zero fired pixels is possible up to a few MIPs (probability exp(-10) per shot at 1 MIP).
        const bool ok = std::isfinite(e) && (deposit < 3.f ? e >= 0.f : e > 0.f);
        if (!ok) {
          std::printf("FAIL deposit %g MIP: digitised energy %g\n", deposit, e);
          ++failures;
          break;
        }
        sum += e;
      }
      const float mean = sum / n;
      std::printf("deposit %8g MIP: mean digitised %10g MIP\n", deposit, mean);
      if (mean < 0.99f * previousMean) {
        std::printf("FAIL mean decreases from %g to %g at %g MIP\n", previousMean, mean, deposit);
        ++failures;
      }
      if (deposit >= 1000.f && std::fabs(mean - plateau) > 1e-3f * plateau) {
        std::printf("FAIL full occupancy at %g MIP gives %g MIP, expected %g\n", deposit, mean, plateau);
        ++failures;
      }
      previousMean = mean;
    }
  }

  // 2. The ODD setting of 5% pixel-count miscalibration: still finite and positive at full occupancy.
  {
    DDScintillatorPpdDigi digi;
    configure(digi, 0.05f);
    CLHEP::MTwistEngine engine(54321);
    for (float deposit : {700.f, 1e5f}) {
      for (int i = 0; i < 200; ++i) {
        const float e = digi.getDigitisedEnergy(deposit, engine);
        if (!(e > 0.f) || !std::isfinite(e)) {
          std::printf("FAIL miscalibrated, deposit %g MIP: digitised energy %g\n", deposit, e);
          ++failures;
          break;
        }
      }
    }
  }

  std::printf(failures ? "FAILED (%d)\n" : "PASSED\n", failures);
  return failures ? 1 : 0;
}
