# -- NOVA: The Example Scripts -- #

'''

That every script under examples/ parses. Nothing in the suite imports them, so a syntax error in
one shows only to whoever runs it. The reference engine takes minutes to solve, so the scripts are
compiled here and not run.

Author: Sean Bowman

'''

import glob
import os

import pytest

examples = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'examples')
scripts = sorted(os.path.basename(path) for path in glob.glob(os.path.join(examples, '*.py')))

def testThereAreExamplesToCheck():

    assert 'novaNozzle.py' in scripts

@pytest.mark.parametrize('name', scripts)
def testAnExampleParses(name):

    with open(os.path.join(examples, name), encoding = 'utf-8') as script:
        compile(script.read(), name, 'exec')
