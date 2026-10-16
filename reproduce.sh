#!/usr/bin/env bash
# Reproduces every computation in the paper (about 3 minutes on a laptop).
set -e
cd "$(dirname "$0")"
python3 -m pip install -q -r requirements.txt
echo "== 1. c-phi-6(n) mod 3^14 for n < 4e6 (checked against Andrews' definition)";  python3 cphi6.py 4000000
echo "== 2. numerical checks of Chen-Yin and Tang (1.24)";                            python3 check.py
echo "== 3. reproduce Chen-Yin's L0 and L1";                                           python3 repro.py
echo "== 4. rigorous proofs of the 27 base modular identities (valence formula)";      python3 verify_identities.py | tail -3
echo "== 5. the certificate for (1.24)-(1.26)";                                        python3 orbit_proof.py
echo "== 6. negative control (must print FAILED three times)";                         python3 orbit_proof.py --sharpen | grep CERTIFICATE
echo "== 7. windows vs raw data; direct checks of (1.25), (1.26)";                     python3 crosscheck.py
