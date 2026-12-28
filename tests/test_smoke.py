import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import numpy as np
from invariant_check import InvariantMonitor

def test_seir_positivity_and_conservation():
    def seir(t, y):
        S,E,I,R = y; beta,sigma,gamma = 0.6,0.2,0.1
        return [-beta*S*I, beta*S*I-sigma*E, sigma*E-gamma*I, gamma*I]
    m = InvariantMonitor(invariants=[[1,1,1,1]], strategy='reject', rtol=1e-4, atol=1e-7)
    r = m.solve(seir, 0, 100, [0.99,0.005,0.005,0.0])
    assert r['min_component'] >= -1e-12
    assert r['max_invariant_drift'] < 1e-10
    print('smoke test passed', r['nfev'], r['invariant_rejections'])

if __name__ == '__main__':
    test_seir_positivity_and_conservation()
