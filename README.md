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

Keine externe Abhängigkeiten! Nur Python 3.8+ benötigt.

```bash
cd ccalc
python examples.py  # Beispiele ausführen
```

## Schnellstart

### Operatoren erstellen

```python
from operators import create_operator, OperatorString, OperatorExpression

# Einzelne Operatoren
c_i = create_operator('c', 'i', 'sigma')        # Vernichtungsoperator
c_dag_i = create_operator('cdag', 'i', 'sigma') # Erzeugungsoperator

# Produkte (Order wird beibehalten!)
n_i = OperatorString([c_dag_i, c_i])  # Teilchenzahl-Operator
```

### LaTeX Input verwenden

```python
from latex_parser import parse_latex, to_latex

# LaTeX String parsen
expr = parse_latex(r"\sum_{i,j} c^\dagger_{i,\sigma} c_{j,\sigma}")

# Zurück zu LaTeX
latex_out = to_latex(expr)
```

### Summen über Gitterplätze

```python
from summation import sum_over, SumIndex

# ∑_i c†_i c_i
summed = sum_over(expr, [SumIndex('i'), SumIndex('j')])
```

### Erwartungswerte

```python
from summation import expectation_value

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
from commutators import commutator, anticommutator

# [A, B]
comm = commutator(A, B)

# {A, B}  (wichtig für Fermionen!)
anticomm = anticommutator(A, B)
```

### Normal Ordering

```python
from commutators import normal_order

# c_i c†_j → δ_ij - c†_j c_i
normal = normal_order(op_string)
```

## Beispiel: Typische Rechnung

```python
from latex_parser import parse_latex, to_latex
from wick import apply_wick, no_spin_flip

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
├── operators.py       # Basis-Klassen für Operatoren
├── summation.py       # Symbolische Summen und Kronecker-Deltas
├── latex_parser.py    # LaTeX Input/Output
├── commutators.py     # Kommutatoren und Antikommutatoren
├── wick.py           # Wick's Theorem Implementation
├── examples.py       # Beispiele und Tests
└── README.md         # Diese Datei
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
from wick import no_spin_flip, no_double_dagger, no_double_annihilation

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
