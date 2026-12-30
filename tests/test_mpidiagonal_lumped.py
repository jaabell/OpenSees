"""system MPIDiagonal <-lumped> in OpenSeesMP. Set OPENSEES_MP to its path (and MPIEXEC if not mpiexec).

A free chain of trusses with consistent mass, one truss per process, neighbours sharing a node. The consistent
mass of a truss is rho A L/6 [2 1; 1 2], with row sums rho A L/2. Every truss puts the force (rho A L/2) a0 on
both of its nodes, so from rest the first step of an explicit analysis gives, at every node,

   a = a0       with -lumped      (row sum on the diagonal, the total mass is kept)
   a = 1.5 a0   without -lumped   (only the diagonal rho A L/3 is kept)
"""
import os
import shlex
import subprocess

import pytest

EXECUTABLE = os.environ.get('OPENSEES_MP')
MPIEXEC = shlex.split(os.environ.get('MPIEXEC', 'mpiexec'))
pytestmark = pytest.mark.skipif(not EXECUTABLE, reason='set OPENSEES_MP to test the OpenSeesMP executable')

RHO = 6.0
A0 = 2.0

MODEL = """
set i [expr {[getPID] + 1}]
set j [expr {$i + 1}]
model basic -ndm 1 -ndf 1
node $i $i
node $j $j
uniaxialMaterial Elastic 1 100.0
element Truss $i $i $j 1.0 1 -rho %(rho)g -cMass 1
timeSeries Constant 1
pattern Plain 1 1 {load $i %(force)g; load $j %(force)g}
constraints Plain
numberer ParallelPlain
system %(system)s
algorithm Linear
integrator ExplicitDifference
analysis Transient
if {[analyze 1 1.0] != 0} {error "analyze failed"}
puts "accel [nodeAccel $i 1] [nodeAccel $j 1]"
"""


@pytest.mark.parametrize('processes', [1, 2, 3])
@pytest.mark.parametrize('system, expected', [('MPIDiagonal -lumped', A0),
                                              ('MPIDiagonal lumped', A0),
                                              ('MPIDiagonal', 1.5*A0)])
def test_acceleration(tmp_path, processes, system, expected):
    script = tmp_path / 'chain.tcl'
    script.write_text(MODEL % {'rho': RHO, 'force': 0.5*RHO*A0, 'system': system})
    result = subprocess.run(MPIEXEC + ['-n', str(processes), EXECUTABLE, str(script)],
                            capture_output=True, text=True, cwd=tmp_path)
    output = result.stdout + result.stderr
    words = output.split()
    values = [float(words[k + n]) for k, word in enumerate(words) if word == 'accel' for n in (1, 2)]
    assert len(values) == 2*processes, output[-1000:]
    assert values == pytest.approx([expected]*(2*processes), rel=1e-12)
