# Fermionic Operator Framework (ccalc)

Ein Python-Framework für symbolische Berechnungen in der Vielteilchenphysik mit **Second Quantization**. 

Speziell entwickelt für **Strongly Correlated Electrons** und die Anwendung von **Wick's Theorem**.

## Features

✅ **Non-kommutative Operatoren**: Die Operator-Reihenfolge wird strikt beibehalten!  
✅ **Fermionische Antikommutationsregeln**: Automatische Anwendung von `{c_i, c†_j} = δ_ij`  
✅ **LaTeX Input/Output**: Eingabe und Ausgabe als LaTeX-Strings  
✅ **Symbolische Summen**: `∑_{i,j}` ohne alle Terme auszuschreiben  
✅ **Kronecker-Delta Vereinfachung**: Automatische Vereinfachung bei Summation über δ  
✅ **Kommutatoren & Antikommutatoren**: `[A,B]` und `{A,B}` Berechnungen  
✅ **Hermitian Conjugate**: `h.c.` Notation und `(AB)† = B†A†`  
✅ **Wick's Theorem**: Implementation für Kontraktionen (in Entwicklung)  
✅ **Normal Ordering**: Automatische Anordnung (alle c† nach links)  

## Installation

Keine externe Abhängigkeiten! Nur Python 3.11+ benötigt.

```bash
cd ccalc
python -m pip install -e .
python examples/examples.py  # Beispiele ausführen
python -m unittest discover -s tests  # Tests
```

## Schnellstart

### Operatoren erstellen

```python
from ccalc.operators import create_operator, OperatorString, OperatorExpression

# Einzelne Operatoren
c_i = create_operator('c', 'i', 'sigma')        # Vernichtungsoperator
c_dag_i = create_operator('cdag', 'i', 'sigma') # Erzeugungsoperator

# Produkte (Order wird beibehalten!)
n_i = OperatorString([c_dag_i, c_i])  # Teilchenzahl-Operator
```

### LaTeX Input verwenden

```python
from ccalc.latex_parser import parse_latex, to_latex

# LaTeX String parsen
expr = parse_latex(r"\sum_{i,j} c^\dagger_{i,\sigma} c_{j,\sigma}")

# Zurück zu LaTeX
latex_out = to_latex(expr)
```

### Summen über Gitterplätze

```python
from ccalc.summation import sum_over, SumIndex

# ∑_i c†_i c_i
summed = sum_over(expr, [SumIndex('i'), SumIndex('j')])
```

### Erwartungswerte

```python
from ccalc.summation import expectation_value

# ⟨c†_i c_j⟩
expectation = expectation_value(expr, sum_indices=[SumIndex('i')])
```

### Hermitian Conjugate

```python
# Einzelner Term
hc_term = op_string.dagger()

# Expression mit h.c.
expr_with_hc = expr.add_hc()  # expr + expr†
```

### Kommutatoren

```python
from ccalc.commutators import commutator, anticommutator

# [A, B]
comm = commutator(A, B)

# {A, B}  (wichtig für Fermionen!)
anticomm = anticommutator(A, B)
```

### Normal Ordering

```python
from ccalc.commutators import normal_order

# c_i c†_j → δ_ij - c†_j c_i
normal = normal_order(op_string)
```

## Beispiel: Typische Rechnung

```python
from ccalc.latex_parser import parse_latex, to_latex
from ccalc.wick import apply_wick, no_spin_flip

# Input
latex_in = r"\sum_{i,j}\sum_{\sigma,\sigma'} \langle c^\dagger_{i,\sigma} c_{i,\sigma'} c^\dagger_{j,\sigma} c_{j,\sigma'} \rangle"

# Parsen
expr = parse_latex(latex_in)

# Wick's Theorem anwenden (mit constraints)
result = apply_wick(expr, constraints=[no_spin_flip])

# Output
latex_out = to_latex(result)
print(latex_out)
```

## Struktur

```
ccalc/
├── src/ccalc/
│   ├── operators.py       # FermionOperator, OperatorString, OperatorExpression
│   ├── coefficients.py    # Coefficient (Zahl * Symbole, I = imaginäre Einheit)
│   ├── indices.py         # Index, OperatorIndices, LaTeX-Namen
│   ├── summation.py       # Symbolische Summen und Kronecker-Deltas
│   ├── latex_parser.py    # LaTeX Input/Output (rekursiver Parser)
│   ├── commutators.py     # Kommutatoren, Antikommutatoren, Normalordnung
│   ├── wick.py            # Wick's Theorem
│   └── simplify.py        # Koeffizienten vereinfachen
├── tests/                 # unittest, keine Abhängigkeiten
├── examples/              # lauffähige Beispiele
├── docs/                  # OVERVIEW, KNOWN_ISSUES, BRANCHING
└── .github/workflows/     # CI
```

## Wichtige Klassen

- **`FermionOperator`**: Einzelner Operator (c oder c†)
- **`OperatorString`**: Produkt von Operatoren (Order preserved!)
- **`OperatorExpression`**: Summe von OperatorStrings
- **`SummedExpression`**: Expression mit ∑ und ⟨⟩
- **`WickTheorem`**: Kontraktionen für Erwartungswerte

## Physikalische Konventionen

### Antikommutationsregeln

```
{c_i, c_j} = 0
{c†_i, c†_j} = 0
{c_i, c†_j} = δ_ij
```

### Normal Ordering

Alle Erzeugungsoperatoren (c†) stehen links von allen Vernichtungsoperatoren (c).

### Wick's Theorem

Für Erwartungswerte im Grundzustand:
- ⟨c†_i c_j⟩ kann ≠ 0 sein (Besetzung)
- ⟨c_i c_j⟩ = 0
- ⟨c†_i c†_j⟩ = 0

## Constraints für Wick's Theorem

```python
from ccalc.wick import no_spin_flip, no_double_dagger, no_double_annihilation

# Verhindere Spin-Flip
result = apply_wick(expr, constraints=[no_spin_flip])

# Mehrere Constraints
result = apply_wick(expr, constraints=[
    no_spin_flip,
    no_double_dagger
])
```

## Weitere Entwicklung

- [ ] Mehr Simplification-Regeln
- [ ] Momentum-Space Operatoren
- [ ] Imaginary-Time (τ) Support
- [ ] Green's Functions
- [ ] Dyson Equations
- [ ] Automatische Diagramm-Generation

## LaTeX Format Guidelines

### Operatoren
```latex
c_{i,\sigma}           % Vernichtung
c^\dagger_{i,\sigma}   % Erzeugung
c^{\dagger}_{i,\sigma} % Alternative
```

### Summen
```latex
\sum_{i,j}            % Mehrere Indizes
\sum_{i}\sum_{j}      % Verschachtelt OK
```

### Erwartungswerte
```latex
\langle ... \rangle
```

### Hermitian Conjugate
```latex
+ \text{h.c.}
+ h.c.
```

## Lizenz

Frei verwendbar für akademische Zwecke.

## Kontakt

Bei Fragen oder Verbesserungsvorschlägen: Issue auf GitHub öffnen oder Pull Request erstellen!

---

**Viel Erfolg bei deinen Berechnungen in der Vielteilchenphysik!** 🎯

## LaTeX-Syntax (Parser)

- `+`/`-` trennen Terme nur auf oberster Ebene einer Klammer; `i+a_x` in Indizes ist erlaubt.
- `(A - h.c.)` bedeutet $A - A^\dagger$ und bezieht sich auf alles, was in derselben Klammer davor steht.
- Koeffizienten: Zahlen, `\frac{1}{2}`, einzelne Buchstaben mit Indizes (`Z_{i,j}`, `t`). `I t` und `It` sind beide $I\cdot t$. `I` ist die imaginäre Einheit, alle anderen Symbole gelten als reell.
- Unbekannter Text löst einen `ValueError` aus (nichts wird still verworfen).
