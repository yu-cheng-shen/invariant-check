# InvariantCheck

Monitoring positivity and conservation invariants in adaptive ODE integration.

InvariantCheck wraps adaptive Dormand-Prince 5(4) stepping with physical
admissibility checks: component positivity and linear conservation
invariants (c^T y = const). Steps that violate the bounds are rejected and
retried with a halved step; a clipping strategy is included so its damage
to conservation and accuracy can be quantified rather than assumed.

## Installation
Python 3.10+, NumPy, SciPy: `pip install -r requirements.txt`

## Usage
```python
import sys; sys.path.insert(0, 'src')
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
Zhao, C. and Shen, Y. C. InvariantCheck: Monitoring positivity and
conservation invariants in adaptive ODE integration. SoftwareX
[under review; details to be added on publication].

## Licence
MIT (see LICENSE.txt).
