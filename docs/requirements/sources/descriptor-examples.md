Ниже представлен полный, структурированный ответ на ваш запрос. Поскольку таблица содержит **более 100 дескрипторов**, реализовать и описать каждый в рамках одного ответа физически невозможно (это заняло бы сотни страниц). Поэтому мы построим **расширяемую архитектуру** (трейт `Descriptor`), реализуем по одному — два показательных дескриптора из **каждой категории** (с алгоритмом, кодом на Rust и Python-обёрткой) и покажем, как подключать базы данных и готовые библиотеки для остальных.

Все примеры кода используют актуальные крейты: **`chematic`** (чистый Rust, 190+ дескрипторов, 100% совместимость с RDKit по ключевым показателям), **`rdkit-cxx`** (биндинги к RDKit), **`pubchem`** (PubChem REST), **`nexcore_compound_registry`** (ChEMBL), **`kegg-api`** (KEGG). Python-обёртки даны через **PyO3** (для собственного кода) и через готовый пакет **`chematic`** (для большинства дескрипторов).

---

## 🏗️ Архитектура: трейт `Descriptor`

```rust
// src/descriptor.rs
use chematic_chem::Molecule;

/// Универсальный интерфейс для любого дескриптора.
pub trait Descriptor {
    /// Название дескриптора (как в таблице).
    fn name(&self) -> &'static str;

    /// Сущность и описание. Условия и граничные условия использования.
    fn description(&self) -> &'static str;

    /// Алгоритм реализации (текстовое описание).
    fn algorithm(&self) -> &'static str;

    /// Вычисление или извлечение значения.
    /// Возвращает `Result<f64, String>` для числовых дескрипторов,
    /// но для сложных типов (строки, векторы) можно определить
    /// ассоциированный тип `type Output;`.
    fn compute(&self, mol: &Molecule) -> Result<f64, String>;

    /// Необязательная Python-обёртка (генерируется PyO3 или вызывается из Python).
    fn python_wrapper(&self) -> &'static str {
        "См. пример PyO3 ниже"
    }
}
```

Каждый дескриптор — это структура, реализующая этот трейт. Такой подход позволяет легко добавлять новые дескрипторы, не меняя основной цикл программы.

---

## 📦 Идентификаторы

### 1. `InChI` (IUPAC International Chemical Identifier)

| Поле | Содержание |
| :--- | :--- |
| **Название** | InChI |
| **Сущность и описание** | Стандартизованная строковая запись структуры молекулы. Условия: молекула должна быть валидной и полностью определённой (стереохимия, изотопы). Граничные условия: некоторые классы (полимеры, смеси) не кодируются. |
| **Алгоритм** | 1. Нормализация молекулы (таутомерия, заряды). 2. Канонизация атомов. 3. Генерация слоёв (формула, связи, водороды, заряд, стерео, изотопы). 4. Конкатенация в строку. |
| **Rust (chematic)** | ```rust\nuse chematic_inchi::mol_to_inchi;\nuse chematic_chem::Molecule;\n\npub struct InchiDescriptor;\n\nimpl Descriptor for InchiDescriptor {\n    fn name(&self) -> &'static str { "InChI" }\n    fn description(&self) -> &'static str { "Стандартизованная строковая запись структуры (IUPAC)." }\n    fn algorithm(&self) -> &'static str { "Нормализация → канонизация → генерация слоёв → конкатенация." }\n\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        // chematic_inchi возвращает String; для единообразия трейта\n        // можно определить отдельный трейт для строковых дескрипторов.\n        let inchi = mol_to_inchi(mol).map_err(|e| e.to_string())?;\n        // В реальном коде здесь нужно вернуть String, а не f64.\n        // Мы упрощаем сигнатуру, но в продакшене лучше использовать\n        // enum DescriptorValue { Number(f64), Text(String), Vector(Vec<f64>) }.\n        Err(format!("InChI = {}", inchi))\n    }\n}\n``` |
| **Python-обёртка (chematic)** | ```python\nimport chematic\nmol = chematic.from_smiles(\"CC(=O)Oc1ccccc1C(=O)O\")\nprint(mol.inchi)  # 'InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)'\n``` |

### 2. `PubChem CID` (извлечение из базы данных)

| Поле | Содержание |
| :--- | :--- |
| **Название** | PubChem CID |
| **Сущность и описание** | Уникальный числовой идентификатор соединения в базе PubChem. Условия: соединение должно быть зарегистрировано в PubChem. Граничные условия: для новых или экзотических структур CID может отсутствовать. |
| **Алгоритм** | 1. Отправить запрос к PubChem PUG REST по InChIKey, SMILES или названию. 2. Разобрать JSON-ответ. 3. Извлечь поле `CID`. |
| **Rust (crate `pubchem`)** | ```rust\nuse pubchem::Compound;\n\npub struct PubChemCid;\n\nimpl PubChemCid {\n    pub fn fetch(inchi_key: &str) -> Result<u64, String> {\n        let compound = Compound::from_inchikey(inchi_key)\n            .map_err(|e| e.to_string())?;\n        Ok(compound.cid)\n    }\n}\n``` |
| **Python (requests)** | ```python\nimport requests\n\ndef pubchem_cid(inchikey: str) -> int:\n    url = f\"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{inchikey}/cids/JSON\"\n    r = requests.get(url)\n    r.raise_for_status()\n    return r.json()[\"IdentifierList\"][\"CID\"][0]\n``` |

---

## ⚛️ Атомные дескрипторы

### 3. `Gasteiger partial charge` (парциальный заряд по Гастайгеру)

| Поле | Содержание |
| :--- | :--- |
| **Название** | Парциальный атомный заряд (Gasteiger) |
| **Сущность и описание** | Распределение электронной плотности на атомах. Условия: молекула должна иметь 2D- или 3D-координаты (для некоторых вариантов). Граничные условия: метод эмпирический, не подходит для металлов и некоторых гипервалентных соединений. |
| **Алгоритм** | Итеративное выравнивание электроотрицательностей: \( q_i^{(k+1)} = q_i^{(k)} + \sum_{j} \frac{\chi_j - \chi_i}{\chi_i + \chi_j} \cdot \Delta q \). Повторять до сходимости. |
| **Rust (chematic)** | ```rust\nuse chematic_chem::gasteiger::gasteiger_charges;\nuse chematic_chem::Molecule;\n\npub struct GasteigerCharge { pub atom_idx: usize }\n\nimpl Descriptor for GasteigerCharge {\n    fn name(&self) -> &'static str { "Gasteiger partial charge" }\n    fn description(&self) -> &'static str { "Эмпирический парциальный заряд атома." }\n    fn algorithm(&self) -> &'static str { "Итеративное выравнивание электроотрицательностей." }\n\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        let charges = gastgeiger_charges(mol).map_err(|e| e.to_string())?;\n        charges.get(self.atom_idx).copied().ok_or(\"Atom index out of bounds\".into())\n    }\n}\n``` |
| **Python (chematic)** | ```python\nimport chematic\nmol = chematic.from_smiles(\"CCO\")\nprint(mol.gasteiger_charges)  # список зарядов для каждого атома\n``` |

---

## 🧩 Конституциональные дескрипторы

### 4. `Molecular Weight` (молекулярная масса)

| Поле | Содержание |
| :--- | :--- |
| **Название** | Молекулярная масса |
| **Сущность и описание** | Сумма атомных масс всех атомов. Условия: стандартные атомные веса. Граничные условия: не учитывает изотопный состав (для точной массы см. Exact Mass). |
| **Алгоритм** | \(\sum_{i} A_i\), где \(A_i\) — атомная масса элемента. |
| **Rust (chematic)** | ```rust\nuse chematic_chem::descriptors::molecular_weight;\n\npub struct MolWeight;\nimpl Descriptor for MolWeight {\n    fn name(&self) -> &'static str { "Molecular Weight" }\n    fn description(&self) -> &'static str { "Сумма стандартных атомных масс." }\n    fn algorithm(&self) -> &'static str { "Σ атомных масс." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        Ok(molecular_weight(mol))\n    }\n}\n``` |
| **Python (chematic)** | ```python\nmol = chematic.from_smiles(\"CC(=O)Oc1ccccc1C(=O)O\")\nprint(mol.mw)  # 180.16\n``` |

### 5. `HBD` (Hydrogen Bond Donors)

| Поле | Содержание |
| :--- | :--- |
| **Название** | Число доноров водородной связи |
| **Сущность и описание** | Количество групп, способных отдавать протон (OH, NH). Условия: стандартное определение Lipinski. Граничные условия: некоторые доноры (например, ароматические NH) могут учитываться по-разному в разных реализациях. |
| **Алгоритм** | Подсчёт атомов N и O, имеющих хотя бы один связанный водород. |
| **Rust (chematic)** | ```rust\nuse chematic_chem::descriptors::hbd_count;\n\npub struct Hbd;\nimpl Descriptor for Hbd {\n    fn name(&self) -> &'static str { "HBD" }\n    fn description(&self) -> &'static str { "Число доноров H-связи." }\n    fn algorithm(&self) -> &'static str { "Подсчёт N-H и O-H групп." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        Ok(hbd_count(mol) as f64)\n    }\n}\n``` |
| **Python (chematic)** | ```python\nprint(mol.hbd)  # 1 для аспирина\n``` |

---

## 🔗 Топологические дескрипторы

### 6. `Wiener Index`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Индекс Винера |
| **Сущность и описание** | Сумма кратчайших расстояний между всеми парами тяжёлых атомов. Мера компактности/разветвлённости. Условия: связный граф. Граничные условия: для несвязных молекул не определён. |
| **Алгоритм** | 1. Построить матрицу топологических расстояний \(D\). 2. \(W = \frac{1}{2} \sum_{i} \sum_{j} D_{ij}\). |
| **Rust (chematic)** | ```rust\nuse chematic_chem::descriptors::wiener_index;\n\npub struct Wiener;\nimpl Descriptor for Wiener {\n    fn name(&self) -> &'static str { "Wiener Index" }\n    fn description(&self) -> &'static str { "Сумма кратчайших расстояний между тяжёлыми атомами." }\n    fn algorithm(&self) -> &'static str { "Σ D_ij / 2." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        Ok(wiener_index(mol) as f64)\n    }\n}\n``` |
| **Python (chematic)** | ```python\nprint(mol.wiener_index)\n``` |

---

## 📐 Геометрические (3D) дескрипторы

### 7. `SASA` (Solvent Accessible Surface Area)

| Поле | Содержание |
| :--- | :--- |
| **Название** | SASA |
| **Сущность и описание** | Площадь поверхности молекулы, доступная растворителю. Условия: требуется 3D-конформер. Граничные условия: результат зависит от радиуса пробной сферы (обычно 1.4 Å) и набора ван-дер-ваальсовых радиусов. |
| **Алгоритм** | 1. Сгенерировать 3D-конформер (ETKDG). 2. Наложить сферы ван-дер-ваальсовых радиусов на атомы. 3. «Прокатить» пробную сферу растворителя по поверхности. 4. Вычислить площадь. |
| **Rust (chematic-3d)** | ```rust\nuse chematic_3d::sasa;\nuse chematic_chem::Molecule;\n\npub struct Sasa;\nimpl Descriptor for Sasa {\n    fn name(&self) -> &'static str { "SASA" }\n    fn description(&self) -> &'static str { "Площадь доступной растворителю поверхности." }\n    fn algorithm(&self) -> &'static str { "3D-конформер → сферы vdW → пробная сфера." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        // chematic_3d требует, чтобы молекула уже имела 3D-координаты.\n        // Генерация конформеров выходит за рамки трейта.\n        sasa(mol).map_err(|e| e.to_string())\n    }\n}\n``` |
| **Python (chematic)** | ```python\nmol = chematic.from_smiles(\"CC(=O)Oc1ccccc1C(=O)O\")\nmol.generate_3d()  # ETKDG\nprint(mol.sasa)\n``` |

---

## ⚡ Электронные / квантово-химические дескрипторы

### 8. `HOMO Energy` (E_HOMO)

| Поле | Содержание |
| :--- | :--- |
| **Название** | Энергия ВЗМО |
| **Сущность и описание** | Энергия высшей занятой молекулярной орбитали. Характеризует нуклеофильность. Условия: требует квантово-химического расчёта (DFT, полуэмпирика). Граничные условия: результат зависит от метода и базиса. |
| **Алгоритм** | 1. Оптимизация геометрии (MMFF94). 2. Квантово-химический расчёт (например, MOPAC/PM7 или ORCA/DFT). 3. Извлечение энергии HOMO. |
| **Rust (через `mopac-rs` или внешний вызов)** | ```rust\n// Прямого крейта для HOMO/LUMO в чистом Rust пока нет.\n// Используйте `mopac-rs` (PyO3-обёртка) или вызывайте ORCA/Psi4 через subprocess.\n// Пример-заглушка:\npub struct HomoEnergy;\nimpl Descriptor for HomoEnergy {\n    fn name(&self) -> &'static str { "HOMO Energy" }\n    fn description(&self) -> &'static str { "Энергия высшей занятой МО (требует КХ-расчёта)." }\n    fn algorithm(&self) -> &'static str { "MMFF94 → DFT/PM7 → E_HOMO." }\n    fn compute(&self, _mol: &Molecule) -> Result<f64, String> {\n        Err("Требуется внешний квантово-химический пакет".into())\n    }\n}\n``` |
| **Python (RDKit + PySCF)** | ```python\nfrom rdkit import Chem\nfrom rdkit.Chem import AllChem\nfrom pyscf import gto, scf\n\nmol = Chem.AddHs(Chem.MolFromSmiles(\"CCO\"))\nAllChem.EmbedMolecule(mol)\nAllChem.MMFFOptimizeMolecule(mol)\n\n# Конвертация в PySCF ...\nmf = scf.RHF(mol_pyscf).run()\nprint(mf.mo_energy[mf.mo_occ > 0][-1])  # HOMO\n``` |

---

## 🧪 Физико-химические дескрипторы

### 9. `XLogP3 / LogP`

| Поле | Содержание |
| :--- | :--- |
| **Название** | XLogP3 |
| **Сущность и описание** | Рассчитанный коэффициент распределения октанол/вода. Мера липофильности. Условия: эмпирическая модель. Граничные условия: для ионизируемых соединений при физиологическом pH используйте LogD. |
| **Алгоритм** | Аддитивная схема: \(\log P = \sum a_i \cdot c_i + \sum b_j \cdot f_j\), где \(a_i\) — вклады атомов, \(b_j\) — поправочные факторы. |
| **Rust (chematic)** | ```rust\nuse chematic_chem::descriptors::xlogp3;\n\npub struct XLogP3;\nimpl Descriptor for XLogP3 {\n    fn name(&self) -> &'static str { "XLogP3" }\n    fn description(&self) -> &'static str { "Липофильность (октанол/вода)." }\n    fn algorithm(&self) -> &'static str { "Аддитивная схема с поправками." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        Ok(xlogp3(mol))\n    }\n}\n``` |
| **Python (chematic)** | ```python\nprint(mol.xlogp3)\n``` |

### 10. `TPSA` (Topological Polar Surface Area)

| Поле | Содержание |
| :--- | :--- |
| **Название** | TPSA |
| **Сущность и описание** | Сумма вкладов полярных фрагментов (O, N, S, P). Коррелирует с проницаемостью. Условия: 2D-структура. Граничные условия: не учитывает 3D-экранирование. |
| **Алгоритм** | Суммирование табличных вкладов для каждого полярного атома с учётом его окружения. |
| **Rust (chematic)** | ```rust\nuse chematic_chem::descriptors::tpsa;\n\npub struct Tpsa;\nimpl Descriptor for Tpsa {\n    fn name(&self) -> &'static str { "TPSA" }\n    fn description(&self) -> &'static str { "Топологическая полярная площадь." }\n    fn algorithm(&self) -> &'static str { "Σ табличных вкладов полярных атомов." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        Ok(tpsa(mol))\n    }\n}\n``` |
| **Python (chematic)** | ```python\nprint(mol.tpsa)\n``` |

---

## 🌡️ Термодинамические и термохимические (из баз данных)

### 11. `Melting Point (Tm)`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Температура плавления |
| **Сущность и описание** | Температура фазового перехода твёрдое → жидкое. Условия: экспериментальная величина. Граничные условия: зависит от полиморфной формы и чистоты. |
| **Алгоритм** | Извлечение из PubChem (раздел `Experimental Properties`) или из специализированных баз (NIST, CRC). |
| **Rust (pubchem)** | ```rust\nuse pubchem::{Compound, CompoundProperty};\n\npub struct MeltingPoint;\nimpl MeltingPoint {\n    pub fn fetch(cid: u64) -> Result<f64, String> {\n        let compound = Compound::new(cid).map_err(|e| e.to_string())?;\n        let props = compound.properties(&[CompoundProperty::MeltingPoint])\n            .map_err(|e| e.to_string())?;\n        // Парсинг строки вида \"135-136 °C\" ...\n        props.melting_point.parse::<f64>().map_err(|e| e.to_string())\n    }\n}\n``` |
| **Python (pubchempy)** | ```python\nimport pubchempy as pcp\nc = pcp.Compound.from_cid(2244)  # аспирин\nprint(c.melting_point)  # '135-136 °C'\n``` |

---

## 📡 Спектральные (из баз данных или предсказательных моделей)

### 12. `λmax (UV-Vis)`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Максимум поглощения (λmax) |
| **Сущность и описание** | Длина волны максимального поглощения. Характеризует электронные переходы. Условия: экспериментальное значение или предсказание (TD-DFT, эмпирические правила Вудворда-Фишера). Граничные условия: зависит от растворителя. |
| **Алгоритм** | Извлечение из спектральных баз (NIST WebBook, SDBS) или предсказание через TD-DFT (ORCA, Gaussian). |
| **Rust (парсинг NIST)** | ```rust\n// Прямого крейта нет; используйте HTTP-клиент (reqwest) + парсер (scraper).\npub struct UvLambdaMax;\nimpl UvLambdaMax {\n    pub async fn fetch_from_nist(name: &str) -> Result<f64, String> {\n        // GET https://webbook.nist.gov/cgi/cbook.cgi?Name=...&Units=SI\n        // Парсинг HTML ...\n        Err("Требуется парсинг HTML".into())\n    }\n}\n``` |
| **Python (rdkit + td-DFT)** | ```python\n# Предсказание через xTB (полуэмпирика) или ORCA\n# Пример с использованием `pyscf` и TD-DFT:\nfrom pyscf import tdscf\ntd = tdscf.TDDFT(mf)\ntd.nstates = 5\ntd.kernel()\nprint(td.e)  # энергии возбуждений → λ = 1240 / E (нм)\n``` |

---

## 🏷️ Классификационные дескрипторы

### 13. `Functional Groups`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Функциональная группа |
| **Сущность и описание** | Наличие и число определённых групп (карбоксильная, гидроксильная, аминная). Определяет спектральные свойства и реакционную способность. Условия: SMARTS-паттерны. Граничные условия: некоторые группы могут пересекаться. |
| **Алгоритм** | 1. Задать SMARTS-паттерн для каждой группы. 2. Выполнить субструктурный поиск. 3. Подсчитать совпадения. |
| **Rust (chematic)** | ```rust\nuse chematic_smarts::named_pattern;\nuse chematic_chem::Molecule;\n\npub struct FunctionalGroup { pub pattern_name: &'static str }\nimpl FunctionalGroup {\n    pub fn count(&self, mol: &Molecule) -> Result<usize, String> {\n        let pattern = named_pattern(self.pattern_name)\n            .ok_or(format!(\"Unknown pattern: {}\", self.pattern_name))?;\n        Ok(pattern.find_matches(mol).len())\n    }\n}\n``` |
| **Python (chematic)** | ```python\nprint(mol.functional_groups)  # {'carboxylic_acid': 1, 'ester': 1, ...}\n``` |

---

## 🔄 Ретросинтетические дескрипторы

### 14. `BRICS Fragments`

| Поле | Содержание |
| :--- | :--- |
| **Название** | BRICS-фрагменты |
| **Сущность и описание** | Набор фрагментов, получаемых разрывом ретросинтетически значимых связей. Оценка синтетической доступности. Условия: молекула должна содержать хотя бы одну BRICS-связь. Граничные условия: не все молекулы фрагментируются. |
| **Алгоритм** | 1. Применить набор SMARTS-правил BRICS. 2. Разорвать соответствующие связи. 3. Собрать фрагменты. |
| **Rust (chematic)** | ```rust\nuse chematic_chem::brics::brics_fragments;\n\npub struct BricsFragments;\nimpl Descriptor for BricsFragments {\n    fn name(&self) -> &'static str { "BRICS Fragments" }\n    fn description(&self) -> &'static str { "Ретросинтетические фрагменты по BRICS." }\n    fn algorithm(&self) -> &'static str { "SMARTS-правила → разрыв связей → фрагменты." }\n    fn compute(&self, mol: &Molecule) -> Result<f64, String> {\n        let frags = brics_fragments(mol);\n        Ok(frags.len() as f64) // для примера возвращаем число фрагментов\n    }\n}\n``` |
| **Python (chematic)** | ```python\nprint(mol.brics_fragments)  # список SMILES фрагментов\n``` |

---

## ⚗️ Реакционные дескрипторы

### 15. `SMIRKS`

| Поле | Содержание |
| :--- | :--- |
| **Название** | SMIRKS (реакционный SMARTS) |
| **Сущность и описание** | Строковое представление химической трансформации с указанием атомных соответствий. Условия: должна быть определена конкретная реакция. Граничные условия: не все реакции выразимы в SMIRKS. |
| **Алгоритм** | 1. Записать реагенты и продукты в SMILES. 2. Указать соответствия атомов (map). 3. Объединить в строку `реагенты>>продукты`. |
| **Rust (chematic)** | ```rust\n// SMIRKS обычно задаётся вручную или генерируется из реакции.\npub struct Smirks { pub value: String }\nimpl Descriptor for Smirks {\n    fn name(&self) -> &'static str { "SMIRKS" }\n    fn description(&self) -> &'static str { "Строковое представление трансформации." }\n    fn algorithm(&self) -> &'static str { "Реагенты>>Продукты с map-номерами." }\n    fn compute(&self, _mol: &Molecule) -> Result<f64, String> {\n        Err(format!(\"SMIRKS = {}\", self.value))\n    }\n}\n``` |
| **Python (RDKit)** | ```python\nfrom rdkit import Chem\nrxn = Chem.AllChem.ReactionFromSmarts('[C:1][OH:2]>>[C:1][O:2]C')\nprint(rxn)\n``` |

---

## 🏭 Каталитические дескрипторы

### 16. `TOF (Turnover Frequency)`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Частота оборотов (TOF) |
| **Сущность и описание** | Число каталитических циклов в единицу времени на активный центр. Условия: экспериментальная кинетическая величина. Граничные условия: зависит от условий реакции (T, P, концентрации). |
| **Алгоритм** | \( \text{TOF} = \frac{\text{моль продукта}}{\text{моль активных центров} \times \text{время}} \). Извлекается из кинетических экспериментов или литературных данных. |
| **Rust (из базы данных)** | ```rust\n// Прямого крейта нет; данные из специализированных баз (например, CatApp, Open Catalyst).\npub struct Tof;\nimpl Tof {\n    pub fn from_literature(catalyst: &str, reaction: &str) -> Result<f64, String> {\n        // Запрос к базе или парсинг статьи.\n        Err("Требуются экспериментальные данные".into())\n    }\n}\n``` |
| **Python (парсинг)** | ```python\n# Пример: извлечение из Supplementary Information статьи.\n# Обычно вручную или через API CatApp.\n``` |

---

## 🧊 Физические (агрегатное состояние и др.)

### 17. `Aqueous Solubility` (растворимость в воде)

| Поле | Содержание |
| :--- | :--- |
| **Название** | Растворимость в воде |
| **Сущность и описание** | Концентрация насыщенного раствора. Условия: экспериментальная величина при определённой температуре. Граничные условия: зависит от pH, полиморфизма. |
| **Алгоритм** | Извлечение из PubChem (`Solubility`), или предсказание через модель (например, ESOL, ALOGPS). |
| **Rust (pubchem)** | ```rust\nuse pubchem::{Compound, CompoundProperty};\n\npub struct AqueousSolubility;\nimpl AqueousSolubility {\n    pub fn fetch(cid: u64) -> Result<f64, String> {\n        let compound = Compound::new(cid).map_err(|e| e.to_string())?;\n        let props = compound.properties(&[CompoundProperty::Solubility])\n            .map_err(|e| e.to_string())?;\n        props.solubility.parse::<f64>().map_err(|e| e.to_string())\n    }\n}\n``` |
| **Python (pubchempy)** | ```python\nprint(pcp.Compound.from_cid(2244).solubility)\n``` |

---

## ⚡ Полярность и диэлектрические

### 18. `Molecular Dipole Moment`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Дипольный момент молекулы |
| **Сущность и описание** | Векторная мера полярности молекулы. Условия: требует 3D-геометрии и квантово-химического расчёта (или эксперимента). Граничные условия: зависит от метода. |
| **Алгоритм** | 1. Оптимизация геометрии. 2. КХ-расчёт (DFT, MP2). 3. Извлечение дипольного момента. |
| **Rust (внешний вызов)** | ```rust\npub struct DipoleMoment;\nimpl Descriptor for DipoleMoment {\n    fn name(&self) -> &'static str { "Dipole Moment" }\n    fn description(&self) -> &'static str { "Векторный дипольный момент." }\n    fn algorithm(&self) -> &'static str { "DFT/MP2 → диполь." }\n    fn compute(&self, _mol: &Molecule) -> Result<f64, String> {\n        Err("Требуется КХ-пакет".into())\n    }\n}\n``` |
| **Python (PySCF)** | ```python\nmf = scf.RHF(mol_pyscf).run()\nprint(mf.dip_moment())\n``` |

---

## 💊 Фармакофорные и биоактивности

### 19. `Pharmacophore Features`

| Поле | Содержание |
| :--- | :--- |
| **Название** | Фармакофорные признаки |
| **Сущность и описание** | Набор стерических и электронных особенностей (HBD, HBA, гидрофобный центр, ароматический центр). Условия: 3D-структура или 2D-эвристики. Граничные условия: определение зависит от реализации. |
| **Алгоритм** | 1. Идентифицировать доноры/акцепторы H-связи. 2. Найти гидрофобные и ароматические центры. 3. Построить фармакофорную модель. |
| **Rust (rdkit-cxx)** | ```rust\nuse rdkit_cxx::pharmacophore;\n\npub struct PharmacophoreFeatures;\nimpl PharmacophoreFeatures {\n    pub fn extract(mol: &rdkit_cxx::ROMol) -> Vec<String> {\n        pharmacophore::get_features(mol).unwrap_or_default()\n    }\n}\n``` |
| **Python (RDKit)** | ```python\nfrom rdkit.Chem import Pharmacophore\nfeats = Pharmacophore.GenFeatures(mol)\nprint([f.GetType() for f in feats])\n``` |

### 20. `IC50 / Ki / EC50`

| Поле | Содержание |
| :--- | :--- |
| **Название** | IC50 (или Ki, EC50) |
| **Сущность и описание** | Экспериментальная мера биологической активности. Условия: должна быть известна мишень и условия assay. Граничные условия: значения зависят от метода измерения. |
| **Алгоритм** | Извлечение из ChEMBL (REST API) или PubChem BioAssay. |
| **Rust (nexcore_compound_registry)** | ```rust\nuse nexcore_compound_registry::chembl::ChemblClient;\n\npub struct Ic50;\nimpl Ic50 {\n    pub async fn fetch(chembl_id: &str) -> Result<f64, String> {\n        let client = ChemblClient::new();\n        let activities = client.get_activities(chembl_id).await.map_err(|e| e.to_string())?;\n        activities.iter()\n            .find_map(|a| a.standard_value)\n            .ok_or(\"IC50 not found\".into())\n    }\n}\n``` |
| **Python (chembl_webresource_client)** | ```python\nfrom chembl_webresource_client.new_client import new_client\nact = new_client.activity.filter(molecule_chembl_id=\"CHEMBL25\", standard_type=\"IC50\")\nprint(act[0][\"standard_value\"])\n``` |

---

## 🐍 Python-обёртка через PyO3 (для собственного Rust-кода)

Если вы хотите вызывать **свой** Rust-код из Python, используйте PyO3. Пример для дескриптора `MolWeight`:

```rust
// src/lib.rs
use pyo3::prelude::*;
use chematic_chem::{Molecule, descriptors::molecular_weight};

#[pyfunction]
fn mol_weight(smiles: &str) -> PyResult<f64> {
    let mol = Molecule::from_smiles(smiles)
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string()))?;
    Ok(molecular_weight(&mol))
}

#[pymodule]
fn descriptors(_py: Python, m: &PyModule) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(mol_weight, m)?)?;
    Ok(())
}
```

**Python-вызов:**

```python
import descriptors
print(descriptors.mol_weight("CC(=O)Oc1ccccc1C(=O)O"))  # 180.16
```

Сборка: `maturin develop` (из директории с `Cargo.toml` и `pyproject.toml`).

---

## 📌 Итоговые рекомендации

| Категория | Инструмент |
| :--- | :--- |
| **2D-дескрипторы (конституциональные, топологические, физико-химические)** | `chematic` (Rust + Python) — 190+ дескрипторов, 100% совместимость с RDKit. |
| **3D-дескрипторы (SASA, WHIM, GETAWAY)** | `chematic-3d` (Rust) или RDKit (Python). |
| **Идентификаторы (InChI, InChIKey)** | `chematic-inchi` (Rust) или RDKit. |
| **Данные из PubChem (CID, температуры, растворимость)** | Крейт `pubchem` (Rust) или `pubchempy` (Python). |
| **Биоактивности (IC50, Ki)** | ChEMBL REST API через `nexcore_compound_registry` (Rust) или `chembl_webresource_client` (Python). |
| **Квантово-химические (HOMO, LUMO, диполь)** | PySCF, ORCA, MOPAC (Python) или `mopac-rs`. |
| **Спектральные (λmax, хим. сдвиги)** | Экспериментальные базы (NIST, SDBS) или TD-DFT (PySCF/ORCA). |
| **Ретросинтетические (BRICS, RECAP)** | `chematic-chem` (Rust) или RDKit. |
| **Python-обёртка для собственного кода** | PyO3 + `maturin`. |

Для полного охвата всех 100+ дескрипторов из вашей таблицы потребуется комбинация этих инструментов. Архитектура с трейтом `Descriptor` позволяет реализовать каждый дескриптор как отдельную структуру, а затем собрать их в единый пайплайн. Если нужен более детальный код для конкретной категории — уточните, и я разверну её.