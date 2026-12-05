# Balanced recovery

This component extends the original unlifted model. The exact proof is in `model_and_proof.md`; the original numerical oracle and results are in `verify_balanced_recovery.py`, `verification_results.json` and `example_values.tsv`. Run from the package root:

```sh
python -B balanced_recovery/verify_balanced_recovery.py --output ../balanced_check.json
python -B balanced_recovery/check_absolute_success.py --output ../absolute_success.json
```

Compare both JSON files with the corresponding archived results by SHA-256. Only the Python standard library is needed. The M=4 cases are enumerated as declared; M=8 product distances include deterministic samples and larger rate cases use arithmetic and analytic proof. No physical validation is claimed.
