"""Checks what Figure 5 adds to the archived orbit: proton return and the size of each gradient's change."""
import sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'src'),str(root),str(Path(__file__).resolve().parent)]
import relay_figures as r
from electrochemical_hysteresis import ElectrochemicalParameters,simulate_cycle
P=ElectrochemicalParameters()
S=simulate_cycle(P,cycles=1,steps_per_cycle=4000,initial_delta_psi=float(r.rows[0]['delta_psi_mV'])/1000,
                 initial_delta_ph=float(r.rows[0]['delta_pH']),initial_relay=1,max_internal_step=1/128,
                 relative_tolerance=1e-11,absolute_tolerance=1e-13)
def test_orbit_and_return_match_the_model():
    total=np.asarray(S['atp_return_flux_equivalent'])+np.asarray(S['leak_flux_equivalent'])
    assert np.abs(total[:-1]-r.back).max()<1e-9
    assert np.abs(np.asarray(S['pump_flux_equivalent'])[:-1]-r.pump).max()<1e-9
    assert np.abs(1000*np.asarray(S['delta_p'])[:-1]-r.p).max()<1e-6
def test_schematic_labels_match_the_parameters():
    assert (P.electrical_partition,P.electrical_storage_time,P.chemical_storage_time)==(.78,2.,5.4)
    assert np.allclose([r.p_off,r.p_on],[1000*P.hysteresis_off_v,1000*P.hysteresis_on_v])
def test_potential_carries_most_of_the_swing():
    assert abs(np.ptp(r.psi)-31.68)<.01 and abs(np.ptp(r.chem)-3.31)<.01
