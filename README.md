# InvariantCheck

Version 1.0.1. Archived at Zenodo: https://doi.org/10.5281/zenodo.25755145

Monitoring positivity and conservation invariants in adaptive ODE integration.

InvariantCheck wraps adaptive Dormand-Prince 5(4) stepping with physical
admissibility checks: component positivity and linear conservation
invariants (c^T y = const). Steps that violate the bounds are rejected and
retried with a halved step; a clipping strategy is included so its damage
to conservation and accuracy can be quantified rather than assumed.

## Installation
Python 3.10+, NumPy, and SciPy are required. From the repository root:

```bash
pip install -e .
```

## Usage
```python
from invariant_check import InvariantMonitor
monitor = InvariantMonitor(invariants=[[1,1,1,1]], strategy='reject',
                           rtol=1e-4, atol=1e-7, pos_tol=1e-8)
result = monitor.solve(fun, t0, t1, y0)
print(result['min_component'], result['max_invariant_drift'],
      result['invariant_rejections'], result['nfev'])
```

## Examples and tests
- `python examples/benchmark.py` regenerates `examples/results.json`
  (decay chain, HIRES, SEIR, Lotka-Volterra; none/reject/clip).
- `python tests/test_smoke.py`

## Citation
Zhao, C. and Shen, Y. InvariantCheck: Monitoring positivity and
conservation invariants in adaptive ODE integration, version 1.0.1.
SoftwareX [under review; details to be added on publication].
Archived software: https://doi.org/10.5281/zenodo.25755145

## Licence
MIT (see LICENSE.txt).
