"""
Simple tests for the ccalc framework
Run with: python3 test_basic.py
"""

from ccalc.operators import create_operator, OperatorString, OperatorExpression
from ccalc.latex_parser import parse_latex, to_latex
from ccalc.commutators import normal_order, commutator, anticommutator
from ccalc.summation import expectation_value


def test_operator_creation():
    """Test basic operator creation."""
    print("Test 1: Operator creation... ", end="")
    c = create_operator('c', 'i', 'sigma')
    c_dag = create_operator('cdag', 'i', 'sigma')
    
    assert c.is_annihilation()
    assert c_dag.is_creation()
    print("✓")


def test_hermitian_conjugate():
    """Test hermitian conjugate."""
    print("Test 2: Hermitian conjugate... ", end="")
    c = create_operator('c', 'i', 'sigma')
    c_dag = c.dagger()
    
    assert c_dag.is_creation()
    assert c_dag.dagger().is_annihilation()
    print("✓")


def test_operator_string():
    """Test operator strings."""
    print("Test 3: Operator strings... ", end="")
    c_dag = create_operator('cdag', 'i', 'sigma')
    c = create_operator('c', 'i', 'sigma')
    
    n_i = OperatorString([c_dag, c])
    assert len(n_i) == 2
    
    n_i_dag = n_i.dagger()
    # (c† c)† = c† c (number operator is hermitian)
    assert len(n_i_dag) == 2
    print("✓")


def test_expression_addition():
    """Test adding expressions."""
    print("Test 4: Expression addition... ", end="")
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    
    term = OperatorString([c_dag_i, c_j])
    expr = OperatorExpression([term])
    expr_hc = expr.add_hc()
    
    assert len(expr_hc.terms) == 2  # original + h.c.
    print("✓")


def test_latex_parsing():
    """Test LaTeX parsing."""
    print("Test 5: LaTeX parsing... ", end="")
    latex_in = r"c^\dagger_{i,\sigma} c_{j,\sigma}"
    expr = parse_latex(latex_in)
    
    assert len(expr.expression.terms) == 1
    assert len(expr.expression.terms[0].operators) == 2
    print("✓")


def test_latex_roundtrip():
    """Test LaTeX input/output roundtrip."""
    print("Test 6: LaTeX roundtrip... ", end="")
    c_dag = create_operator('cdag', 'i', 'sigma')
    c = create_operator('c', 'j', 'sigma')
    
    expr_orig = OperatorExpression([OperatorString([c_dag, c])])
    latex = expr_orig.to_latex()
    
    assert 'c^{\\dag}' in latex
    assert 'c_{' in latex
    from ccalc import parse_latex
    back = parse_latex(latex).expression.terms[0]
    assert back.operators[0].is_creation() and back.operators[1].is_annihilation()
    print("✓")


def test_normal_ordering():
    """Test normal ordering."""
    print("Test 7: Normal ordering... ", end="")
    c = create_operator('c', 'i', 'sigma')
    c_dag = create_operator('cdag', 'j', 'sigma')
    
    # Wrong order: c c†
    wrong = OperatorString([c, c_dag])
    normal = normal_order(wrong)
    
    # Should produce terms (might have delta and reordered term)
    assert len(normal.terms) >= 1
    print("✓")


def test_commutator():
    """Test commutator calculation."""
    print("Test 8: Commutator... ", end="")
    c = create_operator('c', 'i', 'sigma')
    c_dag = create_operator('cdag', 'j', 'sigma')
    
    A = OperatorExpression([OperatorString([c])])
    B = OperatorExpression([OperatorString([c_dag])])
    
    comm = commutator(A, B)
    # [c, c†] = c c† - c† c
    assert len(comm.terms) == 2
    print("✓")


def test_anticommutator():
    """Test anticommutator calculation."""
    print("Test 9: Anticommutator... ", end="")
    c = create_operator('c', 'i', 'sigma')
    c_dag = create_operator('cdag', 'j', 'sigma')
    
    A = OperatorExpression([OperatorString([c])])
    B = OperatorExpression([OperatorString([c_dag])])
    
    anticomm = anticommutator(A, B)
    # {c, c†} = c c† + c† c
    assert len(anticomm.terms) == 2
    print("✓")


def test_expectation_value():
    """Test expectation value creation."""
    print("Test 10: Expectation value... ", end="")
    c_dag = create_operator('cdag', 'i', 'sigma')
    c = create_operator('c', 'j', 'sigma')
    
    expr = OperatorExpression([OperatorString([c_dag, c])])
    ev = expectation_value(expr)
    
    assert ev.is_expectation
    print("✓")


def test_product():
    """Test operator product."""
    print("Test 11: Operator product... ", end="")
    c_dag_i = create_operator('cdag', 'i', 'sigma')
    c_i = create_operator('c', 'i', 'sigma')
    c_dag_j = create_operator('cdag', 'j', 'sigma')
    c_j = create_operator('c', 'j', 'sigma')
    
    n_i = OperatorExpression([OperatorString([c_dag_i, c_i])])
    n_j = OperatorExpression([OperatorString([c_dag_j, c_j])])
    
    product = n_i.multiply(n_j)
    assert len(product.terms) == 1
    assert len(product.terms[0].operators) == 4
    print("✓")


def test_summation():
    """Test summation syntax."""
    print("Test 12: Summation... ", end="")
    from ccalc.summation import sum_over, SumIndex
    
    c_dag = create_operator('cdag', 'i', 'sigma')
    c = create_operator('c', 'i', 'sigma')
    
    expr = OperatorExpression([OperatorString([c_dag, c])])
    summed = sum_over(expr, [SumIndex('i')])
    
    assert len(summed.sum_indices) == 1
    assert summed.sum_indices[0].name == 'i'
    print("✓")


def run_all_tests():
    """Run all tests."""
    print("\n" + "="*60)
    print("Running ccalc tests")
    print("="*60 + "\n")
    
    tests = [
        test_operator_creation,
        test_hermitian_conjugate,
        test_operator_string,
        test_expression_addition,
        test_latex_parsing,
        test_latex_roundtrip,
        test_normal_ordering,
        test_commutator,
        test_anticommutator,
        test_expectation_value,
        test_product,
        test_summation,
    ]
    
    passed = 0
    failed = 0
    
    for test in tests:
        try:
            test()
            passed += 1
        except AssertionError as e:
            print(f"✗ ({e})")
            failed += 1
        except Exception as e:
            print(f"✗ (Error: {e})")
            failed += 1
    
    print("\n" + "="*60)
    print(f"Results: {passed} passed, {failed} failed")
    print("="*60)
    
    if failed == 0:
        print("\n🎉 All tests passed! Framework is working correctly.\n")
    else:
        print(f"\n⚠️  {failed} test(s) failed. Check the implementation.\n")
    
    return failed == 0


if __name__ == "__main__":
    success = run_all_tests()
    exit(0 if success else 1)
