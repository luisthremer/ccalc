"""
Quick Reference Guide for ccalc
================================

Fermionic Operator Framework for Many-Body Physics
"""

# ============================================================================
# IMPORTS
# ============================================================================

from ccalc.operators import (
    create_operator,           # Create c or c† operators
    OperatorString,           # Product of operators (preserves order!)
    OperatorExpression,       # Sum of operator strings
    FermionOperator,          # Single operator class
    OpType,                   # CREATION or ANNIHILATION
    Index,                    # Index for operator (i, σ, etc.)
    OperatorIndices           # Container for all indices
)

from ccalc.summation import (
    SummedExpression,         # Expression with ∑ symbols
    SumIndex,                 # Summation index
    KroneckerDelta,          # δ_{i,j}
    expectation_value,        # Wrap in ⟨⟩
    sum_over                  # Add ∑ to expression
)

from ccalc.latex_parser import (
    parse_latex,              # LaTeX string → Expression
    to_latex,                 # Expression → LaTeX string
    LaTeXParser,             # Parser class
    LaTeXFormatter           # Formatter class
)

from ccalc.commutators import (
    commutator,               # [A, B]
    anticommutator,           # {A, B}
    normal_order,             # c† to the left
    apply_anticommutation_relation  # Swap two operators
)

from ccalc.wick import (
    WickTheorem,              # Wick's theorem class
    apply_wick,               # Apply Wick to expression
    Contraction,              # Pairing of operators
    no_spin_flip,            # Constraint: σ = σ'
    no_double_dagger,        # Constraint: not (c† c†)
    no_double_annihilation   # Constraint: not (c c)
)


# ============================================================================
# BASIC OPERATIONS - CHEAT SHEET
# ============================================================================

"""
CREATE OPERATORS
----------------
c_i = create_operator('c', 'i', 'sigma')           # c_{i,σ}
c_dag = create_operator('cdag', 'i', 'sigma')      # c†_{i,σ}
c_dag = create_operator('c†', 'i', 'sigma')        # Alternative

With concrete values:
c_up = create_operator('c', 'i', 'sigma', spin_val='↑')


OPERATOR PRODUCTS (preserve order!)
-----------------------------------
n_i = OperatorString([c_dag, c])                   # c† c
product = OperatorString([c_dag, c, c_dag2, c2])   # c†_i c_i c†_j c_j


EXPRESSIONS (sums of products)
------------------------------
expr = OperatorExpression([term1, term2, term3])
expr.add_term(new_term)


HERMITIAN CONJUGATE
-------------------
hc = operator.dagger()           # Single operator
hc = op_string.dagger()          # Operator string (reverses!)
hc = expression.dagger()         # Full expression
expr_hc = expr.add_hc()          # expr + expr†


SUMMATIONS
----------
summed = sum_over(expr, [SumIndex('i'), SumIndex('j')])
expectation = expectation_value(expr, [SumIndex('i')])


LaTeX PARSING
-------------
expr = parse_latex(r"\\sum_{{i}} c^\\dagger_{{i,\\sigma}} c_{{i,\\sigma}}")
latex_str = to_latex(expr)


COMMUTATORS
-----------
comm = commutator(A, B)          # [A, B] = AB - BA
anticomm = anticommutator(A, B)  # {A, B} = AB + BA


NORMAL ORDERING
---------------
normal = normal_order(op_string)  # All c† to the left
# Uses: c_i c†_j = δ_{ij} - c†_j c_i


WICK'S THEOREM
--------------
result = apply_wick(summed_expr, constraints=[no_spin_flip])
"""


# ============================================================================
# LaTeX SYNTAX REFERENCE
# ============================================================================

"""
LaTeX SYNTAX SUPPORTED
----------------------

Operators:
  c_{i,\\sigma}              → annihilation
  c^\\dagger_{i,\\sigma}      → creation
  c^{\\dagger}_{i,\\sigma}    → creation (alternative)

Summations:
  \\sum_{i,j}                → sum over i and j
  \\sum_{i}\\sum_{j}         → nested sums (equivalent)

Expectation values:
  \\langle ... \\rangle      → ⟨...⟩

Kronecker delta:
  \\delta_{i,j}              → δ_{ij}

Hermitian conjugate:
  + h.c.                    → + hermitian conjugate
  + \\text{h.c.}            → alternative

Addition:
  term1 + term2             → sum of terms


EXAMPLES
--------
Input:  \\sum_{i} c^\\dagger_{i,\\sigma} c_{i,\\sigma}
Output: Number operator (particle count)

Input:  \\langle c^\\dagger_{i,\\sigma} c_{j,\\sigma} \\rangle
Output: Green's function

Input:  c^\\dagger_{i,\\sigma} c_{j,\\sigma} + h.c.
Output: Hopping term with hermitian conjugate
"""


# ============================================================================
# COMMON PATTERNS
# ============================================================================

"""
NUMBER OPERATOR
---------------
n_i = c†_i c_i
"""
def number_operator(site='i', spin='sigma'):
    c_dag = create_operator('cdag', site, spin)
    c = create_operator('c', site, spin)
    return OperatorString([c_dag, c])


"""
HOPPING TERM
------------
t (c†_i c_j + c†_j c_i)
"""
def hopping_term(site1='i', site2='j', spin='sigma'):
    c_dag_i = create_operator('cdag', site1, spin)
    c_j = create_operator('c', site2, spin)
    hop = OperatorString([c_dag_i, c_j])
    return OperatorExpression([hop]).add_hc()


"""
ON-SITE INTERACTION (Hubbard U)
-------------------------------
U n_{i,↑} n_{i,↓}
"""
def hubbard_interaction(site='i'):
    n_up = number_operator(site, 'up')
    n_down = number_operator(site, 'down')
    return OperatorExpression([n_up]).multiply(OperatorExpression([n_down]))


"""
DENSITY-DENSITY CORRELATION
---------------------------
⟨n_i n_j⟩
"""
def density_correlation(site1='i', site2='j', spin='sigma'):
    n_i = number_operator(site1, spin)
    n_j = number_operator(site2, spin)
    expr = OperatorExpression([n_i]).multiply(OperatorExpression([n_j]))
    return expectation_value(expr)


"""
GREEN'S FUNCTION
----------------
G_{ij}(σ) = ⟨c†_i c_j⟩
"""
def greens_function(site1='i', site2='j', spin='sigma'):
    c_dag = create_operator('cdag', site1, spin)
    c = create_operator('c', site2, spin)
    expr = OperatorExpression([OperatorString([c_dag, c])])
    return expectation_value(expr)


# ============================================================================
# PHYSICAL ANTICOMMUTATION RELATIONS
# ============================================================================

"""
FUNDAMENTAL RELATIONS
--------------------
{c_i, c_j} = 0              (two annihilations)
{c†_i, c†_j} = 0            (two creations)
{c_i, c†_j} = δ_{ij}        (fundamental anticommutator)

IMPORTANT:
c_i c†_j = δ_{ij} - c†_j c_i

This means:
- Swapping operators introduces a minus sign
- Creation-annihilation of same state gives 1 (identity)
"""


# ============================================================================
# WORKFLOW EXAMPLE
# ============================================================================

def example_workflow():
    """
    Complete workflow example: calculate ⟨c†c c†c⟩
    """
    print("Example: Calculate ⟨c†_i c_i c†_j c_j⟩")
    print("-" * 50)
    
    # Step 1: Create operators
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_i = create_operator('c', 'i', 'sigma')
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    
    # Step 2: Build operator string
    ops = OperatorString([c_dag_i, c_i, c_dag_j, c_j])
    print(f"Operator string: {ops}")
    
    # Step 3: Create expression
    expr = OperatorExpression([ops])
    
    # Step 4: Add expectation value
    expectation = expectation_value(expr)
    print(f"Expectation value: {expectation}")
    
    # Step 5: Apply Wick (if needed)
    # result = apply_wick(expectation)
    
    # Step 6: Convert to LaTeX
    latex = to_latex(expectation)
    print(f"LaTeX: {latex}")


# ============================================================================
# TIPS & TRICKS
# ============================================================================

"""
TIPS
----
1. Order matters! c†c ≠ cc†
   Use normal_order() to standardize

2. For LaTeX input, use raw strings: r"\\sum_{i}"
   Double backslashes in regular strings

3. Wick's theorem needs expectation values
   Use expectation_value() first

4. Constraints filter invalid contractions
   Example: no_spin_flip prevents σ ≠ σ'

5. Complex expressions: build step by step
   - Create basic operators
   - Build products
   - Combine with add_hc() or multiply()
   - Add summations last

6. Debug: print intermediate steps
   Every class has __str__() method


COMMON MISTAKES
---------------
× Creating operators without indices
  ✓ Always specify site and spin

× Assuming operators commute
  ✓ They anticommute! Order matters!

× Forgetting hermitian conjugate
  ✓ Physical Hamiltonians are hermitian

× Not using normal ordering
  ✓ Standard form has c† on left

× Confusing c† with c
  ✓ OpType.CREATION vs OpType.ANNIHILATION


PERFORMANCE
-----------
- LaTeX parsing is slower than direct construction
  Use for input/output, not internal calculations

- Normal ordering can create many terms
  Simplify before expanding products

- Wick's theorem: exponential in operator count
  Keep expressions small, use constraints
"""


if __name__ == "__main__":
    print(__doc__)
    print("\n" + "="*70)
    example_workflow()
    print("="*70)
    print("\nFor more examples, run:")
    print("  python3 examples.py")
    print("  python3 demo.py")
    print("  python3 cookbook.py")
