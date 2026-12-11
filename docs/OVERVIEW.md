# Project Overview: ccalc

> Note: the file tree below predates the `src/ccalc/` layout. See README.md for the current structure.

## 🎯 Was wurde erstellt?

Ein vollständiges Python-Framework für **symbolische Berechnungen in der Vielteilchenphysik** mit Second Quantization.

## 📁 Projektstruktur

```
ccalc/
│
├── __init__.py              # Package initialization, exports
├── README.md                # Hauptdokumentation (Deutsch)
├── .gitignore              # Git ignore file
│
├── Core Modules:
│   ├── operators.py         # Fermionische Operatoren (c, c†)
│   ├── summation.py         # Symbolische Summen (∑, δ, ⟨⟩)
│   ├── latex_parser.py      # LaTeX Input/Output
│   ├── commutators.py       # Kommutatoren, Antikommutatoren
│   └── wick.py             # Wick's Theorem
│
├── Examples & Documentation:
│   ├── examples.py          # Umfassende Beispiele
│   ├── demo.py             # Interaktive Demo
│   ├── cookbook.py         # Praktische Rezepte
│   ├── quick_reference.py  # Schnellreferenz
│   └── test_basic.py       # Unit Tests
│
└── OVERVIEW.md             # Diese Datei
```

## ✨ Hauptfeatures

### 1. **Non-kommutative Operatoren**
- Operator-Reihenfolge wird **strikt beibehalten**
- Fermionische Antikommutationsregeln: `{c_i, c†_j} = δ_ij`
- Automatische Anwendung beim Normal Ordering

### 2. **LaTeX Integration**
```python
expr = parse_latex(r"\sum_{i,j} c^\dagger_{i,\sigma} c_{j,\sigma}")
latex_out = to_latex(expr)
```

### 3. **Symbolische Summen**
- Ohne alle Terme auszuschreiben: `∑_{i,j}`
- Kronecker-Delta Vereinfachung
- Automatische Index-Verwaltung

### 4. **Physikalische Operationen**
- Kommutatoren: `[A, B]`
- Antikommutatoren: `{A, B}`
- Hermitian Conjugate: `h.c.`
- Normal Ordering

### 5. **Wick's Theorem**
- Kontraktionen für Erwartungswerte
- Constraints (no spin flip, etc.)
- Automatische Paarbildung

## 🚀 Schnellstart

### Installation
```bash
cd ccalc
python3 test_basic.py  # Tests ausführen
```

### Erste Schritte
```python
from ccalc import create_operator, parse_latex, normal_order

# Operatoren erstellen
c = create_operator('c', 'i', 'sigma')
c_dag = create_operator('cdag', 'i', 'sigma')

# LaTeX parsen
expr = parse_latex(r"\sum_{i} c^\dagger_{i,\sigma} c_{i,\sigma}")

# Normal ordering
from operators import OperatorString
op_str = OperatorString([c, c_dag])
normal = normal_order(op_str)
```

## 📚 Beispiele ausführen

```bash
python3 examples.py          # Umfassende Feature-Demos
python3 demo.py             # Interaktive Beispiele
python3 cookbook.py         # Praktische Rezepte (Hubbard, etc.)
python3 quick_reference.py  # Cheat Sheet
python3 test_basic.py       # Tests (12 Tests)
```

## 🔬 Typische Anwendungen

### Hubbard-Modell
```python
# H = -t ∑_{⟨i,j⟩,σ} (c†_i c_j + h.c.) + U ∑_i n_{i,↑} n_{i,↓}
```

### Green's Funktionen
```python
# G_ij = ⟨c†_i c_j⟩
```

### Dichte-Dichte Korrelation
```python
# ⟨n_i n_j⟩ = ⟨c†_i c_i c†_j c_j⟩
```

## 📖 Dokumentation

1. **README.md** - Hauptdokumentation mit Features und Syntax
2. **quick_reference.py** - Cheat Sheet mit allen wichtigen Funktionen
3. **cookbook.py** - Praktische Rezepte für gängige Rechnungen
4. **examples.py** - Detaillierte Feature-Beispiele

## 🧪 Tests

Alle 12 Tests bestehen:
- Operator-Erstellung
- Hermitian Conjugate
- LaTeX Parsing/Formatting
- Normal Ordering
- Kommutatoren
- Antikommutatoren
- Erwartungswerte
- Produkte
- Summationen

```bash
python3 test_basic.py
# 🎉 All tests passed! Framework is working correctly.
```

## 🎓 Physikalische Konzepte

### Antikommutationsregeln
```
{c_i, c_j} = 0
{c†_i, c†_j} = 0
{c_i, c†_j} = δ_ij
```

### Normal Ordering
Alle Erzeugungsoperatoren (c†) links, alle Vernichtungsoperatoren (c) rechts.

### Wick's Theorem
Erwartungswerte als Summe über alle Kontraktionen:
```
⟨c†_1 c_2 c†_3 c_4⟩ = ⟨c†_1 c_2⟩⟨c†_3 c_4⟩ - ⟨c†_1 c_4⟩⟨c†_3 c_2⟩ + ...
```

## 🔧 Technische Details

### Klassen-Hierarchie
```
FermionOperator          # Einzelner Operator
    ↓
OperatorString          # Produkt (Order preserved!)
    ↓
OperatorExpression      # Summe von Produkten
    ↓
SummedExpression        # Mit ∑ und ⟨⟩
```

### Design-Prinzipien
1. **Immutability**: Operationen erzeugen neue Objekte
2. **Order preservation**: Reihenfolge wird nie automatisch geändert
3. **Explicit over implicit**: Alles muss explizit angegeben werden
4. **LaTeX as interface**: Ein-/Ausgabe in vertrauter Notation

## 🔮 Zukünftige Erweiterungen

- [ ] Momentum-Space Operatoren (k-Raum)
- [ ] Imaginary-Time τ Support
- [ ] Green's Funktionen-Modul
- [ ] Dyson Gleichungen
- [ ] Automatische Diagramm-Generation
- [ ] Matsubara Frequenzen
- [ ] Self-Energy Berechnungen
- [ ] RPA (Random Phase Approximation)
- [ ] Performance-Optimierungen für große Systeme

## 💡 Tipps für die Nutzung

1. **Starte einfach**: Benutze `examples.py` zum Lernen
2. **LaTeX für I/O**: Eingabe/Ausgabe als LaTeX, intern mit Objekten
3. **Step by step**: Baue komplexe Ausdrücke schrittweise auf
4. **Normal ordering**: Standardisiere vor komplexen Operationen
5. **Constraints**: Nutze physikalische Constraints bei Wick

## 📊 Status

✅ **Funktionsfähig** - Alle Basis-Features implementiert  
✅ **Getestet** - 12 Unit Tests bestehen  
✅ **Dokumentiert** - Umfassende Beispiele und Dokumentation  
🔄 **In Entwicklung** - Wick's Theorem kann erweitert werden  

## 🤝 Contribution

Dieses Framework ist für deine Forschung erstellt. Erweitere es nach Bedarf:
- Neue Constraints für Wick
- Zusätzliche Simplification Rules
- Weitere physikalische Modelle

## 📧 Support

Bei Fragen oder Problemen:
1. Schaue in `quick_reference.py`
2. Prüfe die Beispiele in `cookbook.py`
3. Lese die Kommentare im Quellcode

---

**Viel Erfolg bei deinen Berechnungen in der Vielteilchenphysik!** 🎯🔬

Created: October 2025
Framework Version: 0.1.0
