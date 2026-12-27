# Contributing

*How to run the tests, and the design rules this package will not break. Read this before
proposing a change.*
*Author: Alexander Rahman. Licence: MIT.*

## Running the tests

```bash
pip install -e ".[test]"
pytest
```

All 58 tests run in a few seconds and need no data beyond `examples/example_routes.csv`,
which `examples/make_example.py` regenerates deterministically from a fixed seed.

## What a change needs

- A test that fails before it and passes after.
- No change to a reported number without a note in `CHANGELOG.md` saying which number
  moved and why. The numbers in `validation/README.md` are a fixed reference point: if a
  change alters any of them, that is the headline of the change, not a detail.

## Design rules this package keeps

- **Recurrence and distinctiveness are never combined into one score.** They order
  candidates differently, and that disagreement is the output.
- **A patient where the matched comparison could not be made is unknown, not a failure.**
  Report the count, the rate, the unknowns and both bounds together.
- **Patients are scored one at a time and never pooled**, so the largest samples cannot set
  the ranking for everyone.
- **Claims stay inside what the method measures.** It measures distinctiveness within a
  patient. It does not measure clinical usefulness, and the documentation says so.

## Support

This is a small research package maintained by its author. Bug reports with a reproducible
example are welcome; please do not expect same-day replies.
