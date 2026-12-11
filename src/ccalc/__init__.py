"""
ccalc - Fermionic Operator Calculator
======================================

A symbolic calculation framework for many-body physics with second quantization.
Designed for strongly correlated electron systems.

Main modules:
-------------
- operators: Core operator classes (FermionOperator, OperatorString, OperatorExpression)
- summation: Symbolic summations and Kronecker deltas
- latex_parser: LaTeX input/output
- commutators: Commutators, anticommutators, and normal ordering
- wick: Wick's theorem for expectation values

Quick start:
-----------
>>> from ccalc import create_operator, parse_latex, to_latex
>>> c = create_operator('c', 'i', 'sigma')
>>> c_dag = create_operator('cdag', 'i', 'sigma')
>>> expr = parse_latex(r"\\sum_{{i}} c^\\dagger_{{i,\\sigma}} c_{{i,\\sigma}}")
>>> print(to_latex(expr))

Examples:
---------
Run examples:
    python3 examples/examples.py     # Comprehensive examples
    python3 examples/demo.py         # Interactive demo
    python3 examples/cookbook.py     # Practical recipes
    python3 examples/quick_reference.py  # Cheat sheet
"""

# Core operator functionality
from .coefficients import Coefficient
from .operators import (
    FermionOperator,
    OperatorString,
    OperatorExpression,
    OpType,
    Index,
    OperatorIndices,
    create_operator
)

# Summation and symbolic math
from .summation import (
    SummedExpression,
    SumIndex,
    KroneckerDelta,
    expectation_value,
    sum_over
)

# LaTeX support
from .latex_parser import (
    parse_latex,
    to_latex,
    LaTeXParser,
    LaTeXFormatter
)

# Commutators and normal ordering
from .commutators import (
    commutator,
    anticommutator,
    normal_order,
    Commutator,
    Anticommutator,
    apply_anticommutation_relation
)

# Wick's theorem
from .wick import (
    WickTheorem,
    apply_wick,
    Contraction,
    no_spin_flip,
    no_double_dagger,
    no_double_annihilation
)

__version__ = '0.1.0'
__author__ = 'ccalc contributors'

__all__ = [
    # Operators
    'FermionOperator',
    'OperatorString',
    'OperatorExpression',
    'OpType',
    'Index',
    'OperatorIndices',
    'create_operator',
    'Coefficient',
    
    # Summation
    'SummedExpression',
    'SumIndex',
    'KroneckerDelta',
    'expectation_value',
    'sum_over',
    
    # LaTeX
    'parse_latex',
    'to_latex',
    'LaTeXParser',
    'LaTeXFormatter',
    
    # Commutators
    'commutator',
    'anticommutator',
    'normal_order',
    'Commutator',
    'Anticommutator',
    'apply_anticommutation_relation',
    
    # Wick
    'WickTheorem',
    'apply_wick',
    'Contraction',
    'no_spin_flip',
    'no_double_dagger',
    'no_double_annihilation',
]
