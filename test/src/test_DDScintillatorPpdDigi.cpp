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
// Regression test for DDScintillatorPpdDigi at full SiPM occupancy.
// With 400 pixels and 10 photoelectrons per MIP, a deposit above about 665 MIPs makes the fraction of fired pixels round
// to 1.0 in float. CLHEP::RandBinomial returns -1 for p >= 1, so such a hit came back with negative energy and was lost.
// The digitised energy must stay positive, finite and non-decreasing in the deposit across the saturation point.

#include "DDScintillatorPpdDigi.h"

#include "CLHEP/Random/MTwistEngine.h"

#include <cmath>
#include <cstdio>

int main() {
  DDScintillatorPpdDigi digi;
  digi.setPEperMIP(10.f);   // HCAL_PPD_PE_per_MIP of the ODD settings (k4ODD options/ODDdigitisation.py)
  digi.setCalibMIP(1.f);    // energies below are in MIPs
  digi.setNPix(400);        // HCAL_PPD_N_Pixels
  digi.setRandomMisCalibNPix(0.f);

  CLHEP::MTwistEngine engine(12345);
  int failures = 0;
  float previousMean = 0.f;
  // From well below saturation to far above the point where p rounds to 1 (665 MIPs).
  const float deposits[] = {1.f, 10.f, 50.f, 100.f, 300.f, 600.f, 665.f, 700.f, 1000.f, 5000.f, 1e5f};
  for (float deposit : deposits) {
    double sum = 0;
    const int n = 200;
    for (int i = 0; i < n; ++i) {
      const float e = digi.getDigitisedEnergy(deposit, engine);
      if (!(e > 0.f) || !std::isfinite(e)) {
        std::printf("FAIL deposit %g MIP: digitised energy %g\n", deposit, e);
        ++failures;
        break;
      }
      sum += e;
    }
    const float mean = sum / n;
    std::printf("deposit %8g MIP: mean digitised %10g MIP\n", deposit, mean);
    // Saturation compresses the response but must not reverse it.
    if (mean < 0.99f * previousMean) {
      std::printf("FAIL mean decreases from %g to %g at %g MIP\n", previousMean, mean, deposit);
      ++failures;
    }
    previousMean = mean;
  }
  std::printf(failures ? "FAILED (%d)\n" : "PASSED\n", failures);
  return failures ? 1 : 0;
}
