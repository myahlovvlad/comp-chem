Вы правы — дескрипторов, их вариантов и подтипов значительно больше, чем примеров в прошлом ответе. Полный охват в одном сообщении невозможен, но можно построить **расширяемую архитектуру**, которая позволит добавить каждый дескриптор с его алгоритмом, кодом на Rust и Python-обёрткой.

---

## 🏗️ Основа: трейт `Descriptor` с поддержкой вариантов

```rust
// src/descriptor.rs
use chematic_chem::Molecule;

/// Значение, которое может вернуть дескриптор.
pub enum DescriptorValue {
    Number(f64),
    Integer(i64),
    Text(String),
    Vector(Vec<f64>),
    None,
}

pub trait Descriptor {
    fn name(&self) -> &'static str;
    fn description(&self) -> &'static str;
    fn algorithm(&self) -> &'static str;
    /// Условия и граничные условия использования.
    fn constraints(&self) -> &'static str { "" }
    fn compute(&self, mol: &Molecule) -> Result<DescriptorValue, String>;
}
```

Каждый дескриптор — отдельная структура. Варианты одного и того же показателя (например, число колец: общее, ароматических, алифатических, насыщенных, гетероциклов) реализуются как **отдельные структуры**, использующие общий бэкенд.

---

## 📊 Пример расширения: все варианты «числа колец»

В таблице указано лишь «число колец», но RDKit и chematic предоставляют целое семейство:

| Вариант | Функция в RDKit | Функция в chematic |
| :--- | :--- | :--- |
| Общее число колец (SSSR) | `Descriptors.RingCount` | `ring_count` |
| Ароматические кольца | `Descriptors.NumAromaticRings` | `aromatic_ring_count` |
| Алифатические кольца | `Descriptors.NumAliphaticRings` | — |
| Насыщенные кольца | `Descriptors.NumSaturatedRings` | — |
| Алифатические карбоциклы | `Descriptors.NumAliphaticCarbocycles` | — |
| Алифатические гетероциклы | `Descriptors.NumAliphaticHeterocycles` | — |
| Ароматические карбоциклы | `Descriptors.NumAromaticCarbocycles` | — |
| Ароматические гетероциклы | `Descriptors.NumAromaticHeterocycles` | — |
| Насыщенные карбоциклы | `Descriptors.NumSaturatedCarbocycles` | — |
| Насыщенные гетероциклы | `Descriptors.NumSaturatedHeterocycles` | — |
| Гетероциклы (все) | `Descriptors.NumHeterocycles` | — |

Источник: `Descriptors.NumAromaticRings`, `NumAliphaticRings`, `NumSaturatedRings`, `NumHeterocycles`, а также полный список констант дескрипторов.

**Реализация всех вариантов через один параметризованный тип:**

```rust
use chematic_chem::descriptors::*;

pub struct RingCountVariant {
    pub kind: RingKind,
}

#[derive(Clone, Copy)]
pub enum RingKind {
    Total,
    Aromatic,
    Aliphatic,
    Saturated,
    AliphaticCarbocycles,
    AliphaticHeterocycles,
    AromaticCarbocycles,
    AromaticHeterocycles,
    SaturatedCarbocycles,
    SaturatedHeterocycles,
    Heterocycles,
}

impl Descriptor for RingCountVariant {
    fn name(&self) -> &'static str {
        match self.kind {
            RingKind::Total => "Ring Count (total SSSR)",
            RingKind::Aromatic => "Aromatic Ring Count",
            RingKind::Aliphatic => "Aliphatic Ring Count",
            RingKind::Saturated => "Saturated Ring Count",
            RingKind::AliphaticCarbocycles => "Aliphatic Carbocycle Count",
            RingKind::AliphaticHeterocycles => "Aliphatic Heterocycle Count",
            RingKind::AromaticCarbocycles => "Aromatic Carbocycle Count",
            RingKind::AromaticHeterocycles => "Aromatic Heterocycle Count",
            RingKind::SaturatedCarbocycles => "Saturated Carbocycle Count",
            RingKind::SaturatedHeterocycles => "Saturated Heterocycle Count",
            RingKind::Heterocycles => "Heterocycle Count",
        }
    }

    fn description(&self) -> &'static str {
        match self.kind {
            RingKind::Total => "Число независимых циклов (SSSR).",
            RingKind::Aromatic => "Число ароматических циклов.",
            RingKind::Aliphatic => "Число неароматических циклов.",
            RingKind::Saturated => "Число полностью насыщенных циклов.",
            RingKind::AliphaticCarbocycles => "Алифатические карбоциклы (только C).",
            RingKind::AliphaticHeterocycles => "Алифатические гетероциклы (содержат гетероатом).",
            RingKind::AromaticCarbocycles => "Ароматические карбоциклы.",
            RingKind::AromaticHeterocycles => "Ароматические гетероциклы.",
            RingKind::SaturatedCarbocycles => "Насыщенные карбоциклы.",
            RingKind::SaturatedHeterocycles => "Насыщенные гетероциклы.",
            RingKind::Heterocycles => "Любые циклы, содержащие хотя бы один гетероатом.",
        }
    }

    fn algorithm(&self) -> &'static str {
        "Поиск SSSR (Smallest Set of Smallest Rings) → фильтрация по типу атомов и ароматичности."
    }

    fn compute(&self, mol: &Molecule) -> Result<DescriptorValue, String> {
        let n = match self.kind {
            RingKind::Total => ring_count(mol),
            RingKind::Aromatic => aromatic_ring_count(mol),
            RingKind::Aliphatic => ring_count(mol) - aromatic_ring_count(mol),
            RingKind::Saturated => num_saturated_rings(mol), // при наличии
            RingKind::AliphaticCarbocycles => num_aliphatic_carbocycles(mol),
            RingKind::AliphaticHeterocycles => num_aliphatic_heterocycles(mol),
            RingKind::AromaticCarbocycles => num_aromatic_carbocycles(mol),
            RingKind::AromaticHeterocycles => num_aromatic_heterocycles(mol),
            RingKind::SaturatedCarbocycles => num_saturated_carbocycles(mol),
            RingKind::SaturatedHeterocycles => num_saturated_heterocycles(mol),
            RingKind::Heterocycles => num_heterocycles(mol),
        };
        Ok(DescriptorValue::Integer(n as i64))
    }
}
```

**Python-обёртка (PyO3):**

```rust
#[pyfunction]
fn ring_count_variant(smiles: &str, kind: &str) -> PyResult<i64> {
    let mol = chematic_chem::Molecule::from_smiles(smiles)
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string()))?;
    let kind = match kind {
        "total" => RingKind::Total,
        "aromatic" => RingKind::Aromatic,
        // ... остальные варианты
        _ => return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>("unknown kind")),
    };
    let d = RingCountVariant { kind };
    match d.compute(&mol) {
        Ok(DescriptorValue::Integer(n)) => Ok(n),
        _ => Err(PyErr::new::<pyo3::exceptions::PyValueError, _>("computation failed")),
    }
}
```

**Python-вызов:**

```python
import descriptors
print(descriptors.ring_count_variant("c1ccccc1", "aromatic"))  # 1
print(descriptors.ring_count_variant("C1CCCCC1", "saturated")) # 1
```

---

## 🧬 Топологические дескрипторы: полный набор индексов

В таблице перечислены лишь некоторые, но RDKit и chematic предоставляют десятки:

| Группа | Примеры конкретных дескрипторов |
| :--- | :--- |
| **Chi (Kier-Hall)** | `Chi0`, `Chi1`, `Chi0v`, `Chi1v`, `Chi2v`, `Chi3v`, `Chi4v`, `Chi3n`, `Chi4n` … |
| **Kappa shape** | `Kappa1`, `Kappa2`, `Kappa3` |
| **Graph indices** | `BalabanJ`, `BertzCT`, `AvgIpc`, `HallKierAlpha` |
| **Autocorrelation** | `ATS0m`, `ATS1m`, … `ATS8m`, `AUTOCORR2D`, `AUTOCORR3D` |
| **BCUT** | `BCUT2D_MWHI`, `BCUT2D_MWLOW`, `BCUT2D_CHGHI`, `BCUT2D_CHGLO`, … |
| **Другие** | `PetitjeanIndex`, `GraphDiameter`, `GraphRadius`, `EccentricConnectivityIndex`, `HosoyaIndex`, `SchultzMTI`, `GutmanMTI`, `GravitationalIndex` |

**Реализация через параметризованный тип:**

```rust
pub struct TopologicalIndex {
    pub variant: TopoKind,
}

#[derive(Clone, Copy)]
pub enum TopoKind {
    Chi(u8, bool),       // порядок, valence-флаг
    Kappa(u8),           // 1, 2, 3
    BalabanJ,
    BertzCT,
    AvgIpc,
    Wiener,
    Zagreb,
    Petitjean,
    GraphDiameter,
    GraphRadius,
    EccentricConnectivity,
    Hosoya,
    SchultzMTI,
    GutmanMTI,
    Gravitational,
    Autocorr2D(u8),
    Autocorr3D(u8),
}

impl Descriptor for TopologicalIndex {
    fn name(&self) -> &'static str { /* ... */ }
    fn description(&self) -> &'static str { /* ... */ }
    fn algorithm(&self) -> &'static str {
        match self.variant {
            TopoKind::Chi(_, _) => "Сумма по путям/кластерам с весами 1/√(d_i d_j).",
            TopoKind::BalabanJ => "J = (q/(μ+1)) Σ_{связи} 1/√(D_i D_j), где D_i — сумма расстояний.",
            TopoKind::BertzCT => "Сумма сложности связывания и распределения гетероатомов.",
            TopoKind::Wiener => "W = ½ Σ_{i,j} D_ij.",
            TopoKind::Zagreb => "M1 = Σ d_i², M2 = Σ_{связи} d_i d_j.",
            // ...
            _ => "См. литературу по соответствующему индексу.",
        }
    }
    fn compute(&self, mol: &Molecule) -> Result<DescriptorValue, String> {
        let v = match self.variant {
            TopoKind::Chi(order, valence) => chi_index(mol, order, valence),
            TopoKind::Kappa(k) => kappa_shape(mol, k),
            TopoKind::BalabanJ => balaban_j(mol),
            TopoKind::BertzCT => bertz_ct(mol),
            TopoKind::AvgIpc => avg_ipc(mol),
            TopoKind::Wiener => wiener_index(mol),
            TopoKind::Zagreb => zagreb_index(mol),
            TopoKind::Petitjean => petitjean_index(mol),
            TopoKind::GraphDiameter => graph_diameter(mol) as f64,
            TopoKind::GraphRadius => graph_radius(mol) as f64,
            TopoKind::EccentricConnectivity => eccentric_connectivity_index(mol),
            TopoKind::Hosoya => hosoya_index(mol),
            TopoKind::SchultzMTI => schultz_mti(mol),
            TopoKind::GutmanMTI => gutman_mti(mol),
            TopoKind::Gravitational => gravitational_index(mol),
            TopoKind::Autocorr2D(lag) => autocorr_2d(mol, lag),
            TopoKind::Autocorr3D(lag) => autocorr_3d(mol, lag),
        };
        Ok(DescriptorValue::Number(v))
    }
}
```

**Python-обёртка (PyO3):**

```rust
#[pyfunction]
fn topological_index(smiles: &str, variant: &str, order: Option<u8>) -> PyResult<f64> {
    // парсинг variant в TopoKind и вызов compute
    // ...
}
```

**Python-вызов:**

```python
print(descriptors.topological_index("c1ccccc1", "balaban_j"))
print(descriptors.topological_index("CC(C)C", "chi", order=3))
```

---

## 📐 3D-дескрипторы: полный перечень компонент

WHIM, GETAWAY, RDF и 3D-MoRSE — это не один дескриптор, а **наборы** из десятков/сотен компонент:

| Семейство | Число компонент | Источник |
| :--- | :--- | :--- |
| **WHIM** | 114 | `WHIM_0` … `WHIM_113` |
| **GETAWAY** | 273 | `GETAWAY_0` … `GETAWAY_272` |
| **RDF** | 210 | `RDF_0` … `RDF_209` |
| **3D-MoRSE** | ~224 | `MORSE_0` … `MORSE_223` |

Полный набор 3D-дескрипторов в RDKit также включает: `PMI1/2/3`, `NPR1/2`, `Asphericity`, `Eccentricity`, `InertialShapeFactor`, `RadiusOfGyration`, `SpherocityIndex`.

**Реализация через возврат вектора:**

```rust
pub struct WhimDescriptors;

impl Descriptor for WhimDescriptors {
    fn name(&self) -> &'static str { "WHIM (all 114 components)" }
    fn description(&self) -> &'static str { "Взвешенные по инерции молекулярные индексы (Todeschini)." }
    fn algorithm(&self) -> &'static str { "3D-конформер → главные оси инерции → взвешивание атомных свойств → 114 компонент." }
    fn constraints(&self) -> &'static str { "Требуется 3D-конформер (ETKDG + MMFF94). Результат зависит от выбранного конформера." }

    fn compute(&self, mol: &Molecule) -> Result<DescriptorValue, String> {
        let values = whim_descriptors(mol).map_err(|e| e.to_string())?;
        Ok(DescriptorValue::Vector(values))
    }
}
```

**Python-обёртка (PyO3):**

```rust
#[pyfunction]
fn whim(smiles: &str) -> PyResult<Vec<f64>> {
    let mol = generate_3d(smiles)?;
    match WhimDescriptors.compute(&mol) {
        Ok(DescriptorValue::Vector(v)) => Ok(v),
        _ => Err(PyErr::new::<pyo3::exceptions::PyRuntimeError, _>("WHIM failed")),
    }
}
```

---

## 📡 Спектральные дескрипторы: полный набор типов сигналов

Для каждого вида спектроскопии существует множество измеряемых величин:

| Метод | Дескрипторы |
| :--- | :--- |
| **УФ-видимая** | `λmax`, `ε`, положение CT-полос, батохромный/гипсохромный сдвиг, `A(λ)` в нескольких точках |
| **ИК** | `ν` характеристических полос (C=O, O-H, N-H, C≡N, …), интенсивность, ширина, «отпечаток пальцев» |
| **Рамановская** | `Δν`, интенсивность, степень деполяризации, соотношение линий |
| **ЯМР** | `δ` для каждого ядра (¹H, ¹³C, ¹⁵N, ¹⁹F …), интеграл, `J`-константы, `T1`, `T2` |
| **Масс-спектрометрия** | `m/z` молекулярного иона, фрагментарные ионы, изотопный паттерн (M+1, M+2 …), энергия фрагментации (CID/HCD) |

**Реализация одного варианта (пример: ИК-полосы):**

```rust
pub struct IrBand {
    pub group: &'static str, // "C=O", "O-H", ...
}

impl Descriptor for IrBand {
    fn name(&self) -> &'static str { "IR characteristic wavenumber" }
    fn description(&self) -> &'static str { "Положение полосы поглощения характеристической группы." }
    fn algorithm(&self) -> &'static str {
        "Нормальные моды колебаний (DFT) → отбор полос с высокой интенсивностью → сопоставление с табличными диапазонами."
    }
    fn constraints(&self) -> &'static str {
        "Экспериментальные значения зависят от агрегатного состояния и водородных связей; предсказанные — от метода DFT."
    }
    fn compute(&self, _mol: &Molecule) -> Result<DescriptorValue, String> {
        // Требуется внешний КХ-расчёт (ORCA, Gaussian) или спектральная база.
        Err("Требуется внешний КХ-расчёт или база спектров".into())
    }
}
```

---

## 🗄️ Данные из баз: полный перечень полей PubChem и ChEMBL

**PubChem PUG REST** позволяет извлечь десятки полей, включая:

`MolecularFormula`, `MolecularWeight`, `CanonicalSMILES`, `IsomericSMILES`, `InChI`, `InChIKey`, `IUPACName`, `XLogP`, `ExactMass`, `TPSA`, `HBondDonorCount`, `HBondAcceptorCount`, `RotatableBondCount`, `HeavyAtomCount`, `Complexity` и другие. Для экспериментальных свойств (температура плавления, растворимость, давление пара) используется PubChem **View** (`Experimental Properties`).

**ChEMBL API** (`/activity.json`) предоставляет биоактивности с полями `standard_type` (`IC50`, `Ki`, `EC50`, `Kd`, `MIC`, `GI50` …), `standard_value`, `standard_units`, `relation` (`<`, `=`, `>`), `pChEMBL`.

**Rust-клиенты:**

```rust
// PubChem через крейт `pubchem`
use pubchem::{Compound, CompoundProperty};

pub struct PubChemField { pub field: CompoundProperty }

impl PubChemField {
    pub fn fetch(&self, cid: u64) -> Result<String, String> {
        let compound = Compound::new(cid).map_err(|e| e.to_string())?;
        let props = compound.properties(&[self.field]).map_err(|e| e.to_string())?;
        Ok(props.to_string()) // в реальности — извлечение конкретного поля
    }
}
```

```rust
// ChEMBL через `nexcore_compound_registry` или прямой HTTP
use reqwest::Client;

pub async fn fetch_chembl_activities(chembl_id: &str) -> Result<Vec<serde_json::Value>, String> {
    let url = format!("https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={}", chembl_id);
    let resp: serde_json::Value = Client::new().get(&url).send().await
        .map_err(|e| e.to_string())?
        .json().await.map_err(|e| e.to_string())?;
    Ok(resp["activities"].as_array().cloned().unwrap_or_default())
}
```

**Python-обёртки:** `pubchempy` (PubChem) и `chembl_webresource_client` (ChEMBL).

---

## 🧪 Квантово-химические дескрипторы: полный перечень

Помимо `E_HOMO`, `E_LUMO`, `gap`, `μ`, `α`, существуют:

| Дескриптор | Описание |
| :--- | :--- |
| `E_HOMO`, `E_LUMO`, `E_HOMO-1`, `E_LUMO+1` | Энергии нескольких граничных орбиталей |
| `HOMO-LUMO gap` | Разность энергий |
| `Ionization Potential (IP)` | Потенциал ионизации (≈ −E_HOMO по Купмансу) |
| `Electron Affinity (EA)` | Сродство к электрону (≈ −E_LUMO) |
| `Chemical Hardness (η)` | `η = (IP − EA)/2` |
| `Chemical Softness (S)` | `S = 1/(2η)` |
| `Electronegativity (χ)` | `χ = (IP + EA)/2` |
| `Electrophilicity Index (ω)` | `ω = χ²/(2η)` |
| `Nucleophilicity Index (N)` | `N = 1/ω` |
| `Fukui functions f⁺, f⁻, f⁰` | Индексы предпочтительных сайтов атаки |
| `Dual Descriptor` | `f⁽²⁾ = f⁺ − f⁻` |
| `Dipole moment (μ)` | Векторная полярность |
| `Polarizability (α)` | Деформируемость электронного облака |
| `Partial charges (Mulliken, NBO, ESP, Hirshfeld, ADCH)` | Различные схемы распределения заряда |

Все они требуют внешнего КХ-пакета (ORCA, Psi4, Gaussian, xTB). Rust-биндингов к ним пока нет; используется вызов через `subprocess` или PyO3-обёртки (`pyscf`, `psi4`).

---

## 📌 Сводная стратегия покрытия всех дескрипторов

| Категория | Инструмент в Rust | Python-обёртка |
| :--- | :--- | :--- |
| **2D-дескрипторы (конституциональные, топологические, физико-химические)** | `chematic-chem` (190+ дескрипторов, 71 функция) | `chematic` (PyPI) |
| **Идентификаторы** | `chematic-inchi` (InChI/InChIKey) | `chematic` |
| **3D-дескрипторы** | `chematic-3d` (GETAWAY, WHIM, shape-дескрипторы) | `rdkit` (`rdMolDescriptors`) |
| **Ретросинтез** | `chematic-rxn` (60 retro-SMIRKS шаблонов, SA Score) | `rdkit` (`BRICS`, `RECAP`) |
| **Фармакофоры** | `chematic-fp` (`Pharmacophore`-отпечаток) | `rdkit.Chem.Pharmacophore` |
| **PubChem (CID, свойства)** | Крейт `pubchem` | `pubchempy` |
| **ChEMBL (IC50, Ki, EC50)** | `nexcore_compound_registry` / `reqwest` | `chembl_webresource_client` |
| **Квантово-химические** | Внешний вызов (ORCA/Psi4) | `pyscf` / `psi4` |
| **Спектральные** | Внешние базы (NIST, SDBS) или TD-DFT | `pyscf` / `orca` |
| **Термодинамические / физические** | PubChem View, NIST WebBook | `pubchempy`, парсинг |

Архитектура с трейтом `Descriptor` позволяет добавлять каждый вариант как отдельную структуру или параметризованный тип. Полный перечень всех дескрипторов и их подтипов удобно вести в **отдельном реестре** (например, `HashMap<&'static str, Box<dyn Descriptor>>`), который можно расширять без изменения основного пайплайна.

Если нужен развёрнутый код для какой-либо конкретной группы (например, все 273 компоненты GETAWAY или все Chi-индексы), уточните — можно детализировать.