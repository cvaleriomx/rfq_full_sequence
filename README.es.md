# RFQ · de TRANSOPTR a WARP

## Inicio rápido para MIRFQ1

Edita [configs/mirfq1.yaml](configs/mirfq1.yaml) para definir el diseño,
las vanes, el campo aplicado, la fuente continua de protones, la carga
espacial y los planos de diagnóstico. El archivo DAT de TRANSOPTR aporta
la plantilla de óptica. Los TOML anteriores siguen disponibles por separado.

Desde la raíz del repositorio, con Miniforge y el entorno `warp_2` instalado:

```bash
source scripts/activate_rfq.sh
python run_rfq.py mirfq1.yaml
```

En una instalación nueva necesitas Accelerator WARP, Python 3.11 o posterior,
los paquetes de `python -m pip install -e .`, gfortran y TRANSOPTR compilado.
El script de activación usa `RFQ_ENV` si el entorno tiene otro nombre.
[scripts/runoptr.sh](scripts/runoptr.sh) enlaza los objetos de
`$HOME/work1/transoptr-master/src`. Si están en otro lugar, define
`TRANSOPTR_SRC` con el directorio de los archivos `.o`. También puedes
especificar otro lanzador en `transoptr.command`. Las rutas de entrada del
YAML se resuelven desde la raíz. Usa un proceso independiente por etapa WARP.

## Ejecutar una sola etapa

| Comando | Resultado |
|---|---|
| `python run_rfq.py mirfq1.yaml --design` | Diseño y verificación de fase con TRANSOPTR |
| `python run_rfq.py mirfq1.yaml --geometry` | Perfiles convertidos en cuatro vanes, manifiesto y mallas |
| `python run_rfq.py mirfq1.yaml --field` | Mapa externo normalizado y comparación axial |
| `python run_rfq.py mirfq1.yaml --tracking` | Nueva corrida CW en WARP con el mapa existente |
| `python run_rfq.py mirfq1.yaml --analysis` | Análisis de la última corrida terminada |
| `python run_rfq.py mirfq1.yaml --analysis --run 2` | Reprocesar run_002 con la configuración guardada |
| `python run_rfq.py mirfq1.yaml --optimize mirfq1_ga.yaml` | Algoritmo genético NSGA-II sobre el diseño; verifica con WARP y hace tracking de los mejores ([guía](docs/OPTIMIZATION.md)) |

Sin opciones se preparan las etapas faltantes, se lanza un nuevo tracking y se
analiza. Con una opción se requiere que las etapas previas estén disponibles.
El programa muestra la ubicación del registro de cada etapa. Los identificadores
de diseño, geometría y campo dependen de sus parámetros y de las entradas
anteriores. Cambiar la corriente o el número de partículas reutiliza el campo.
Para forzar un cálculo independiente después de cambiar código, ejecutables o
librerías, elige otro `project.name`. Evita ejecutar dos preparaciones simultáneas
del mismo caso.

El caso de referencia usa 30 keV, 162 MHz, 55.2 kV y una corriente nominal CW
de 10 mA. TRANSOPTR conserva la corriente de referencia de su plantilla.
La fase de WARP se deriva de `rf.tracking_phase_deg` restando 90 grados.
Elige `geometry.method: triangles` o `native`. Para incluir el campo propio
activa `space_charge.enabled`. Con `space_charge.vanes: native`, las vanes
están a tierra en el cálculo de Poisson y el mapa RF se aplica una sola vez.
Los valores de `external_field.mesh` y `space_charge.mesh` son independientes.

Para una prueba de entrada usa una copia del YAML con `injection_periods: 1`
y `coast_periods: 0`. Una prueba tan corta no determina la transmisión final.

## Organización de archivos

```text
outputs/MIRFQ1/
  design/<id>/                  # perfiles y verificación
  geometry/<id>/                # STL, NPZ y manifiesto
  fields/triangles/<id>/        # fieldmap.h5, comparación y residual
  fields/native/<id>/
  runs/run_001/
    config.yaml                 # caso utilizado
    inputs.json                 # valores convertidos y rutas de artefactos
    metadata.json               # estado, versiones, commit y segundos
    simulation.log
    particles_final.npz
    particles_final.json
    crossings.csv
    crossings.png
    validation.csv
    summary.json
    figures/validation.png
```

El análisis cuenta el primer cruce hacia delante por PID en cada plano.
La transmisión y la captura usan como denominador todas las partículas
inyectadas. La captura usa la energía objetivo y `diagnostics.capture_tolerance`.
Reprocesar una corrida actualiza únicamente sus resultados de análisis.

El diseño iterativo vive en `rfq_transop_design/`. En `src/rfq_pipeline/`,
`case.py` traduce unidades y `workflow.py` coordina las etapas. Los paquetes
`design/`, `geometry/`, `fields/`, `tracking/`, `space_charge/` y
`diagnostics/` agrupan los cálculos. Las rutas originales de importación se
conservan para los scripts existentes.

---

# Referencia de los comandos anteriores y ejemplos ISAC2


## Campo externo y vanes aterrizadas durante el tracking

Los dos cálculos se configuran por separado. Ejecuta cada comando en un
proceso independiente de WARP. Los ejemplos reutilizan los perfiles generados
por TRANSOPTR en `outputs/mirfq1_sections/vane_geometry.csv`.

| Cálculo | Opción TOML | Efecto |
|---|---|---|
| Mapa RF | `[warp_vanes] geometry_method = "triangles"` | Superficies trianguladas continuas, opción predeterminada |
| Mapa RF | `[warp_vanes] geometry_method = "native"` | Unión balanceada de `ZCylinder` y `Box` |
| Tracking | `[tracking] space_charge = false` | Solo el mapa RF y las intercepciones |
| Tracking | `space_charge = true` y `space_charge_vanes = "none"` | Campo propio sin electrodos internos, comportamiento anterior |
| Tracking | `space_charge = true` y `space_charge_vanes = "native"` | Campo propio con cuatro electrodos a 0 V en MultiGrid3D |

Para generar un mapa nativo en un directorio independiente:

```bash
python -m rfq_pipeline --config configs/mirfq1_native.toml warp-vanes
```

El mapa se calcula con X a +27.6 kV e Y a −27.6 kV y se guarda por voltio
entre vanes. En cada intervalo de los perfiles, la punta circular se sitúa en
la apertura media de sus extremos. Los sólidos se agrupan en uniones de hasta
16 intervalos. Las vistas STL/PNG muestran la envolvente interpolada de
referencia. El método nativo usa escalones axiales y requiere un número par
de subdivisiones del arco para que la malla de referencia incluya la punta.

Para reutilizar el mapa de triángulos existente con vanes nativas aterrizadas:

```bash
python -m rfq_pipeline --config configs/mirfq1_cw_sc.toml track --dry-run
python -m rfq_pipeline --config configs/mirfq1_cw_sc.toml track
```

Para usar el mapa **nativo** y el solver con vanes aterrizadas:

```bash
python -m rfq_pipeline --config configs/mirfq1_cw_sc_native.toml track --dry-run
python -m rfq_pipeline --config configs/mirfq1_cw_sc_native.toml track
```

Los dos ejemplos de carga espacial escriben en directorios distintos.
Para una comprobación corta de la inyección, usa una copia del TOML con
`injection_periods = 1` y `coast_periods = 0` y cambia `output_dir`.
Esta prueba cubre la entrada. La corrida completa con 55 500 pasos requiere
resolver Poisson en cada paso y puede tardar muchas horas.

El manifiesto y los NPZ de las cuatro vanes deben acompañar al mapa.
`addnewegrd` aplica la RF una sola vez. MultiGrid3D resuelve el potencial
del haz con frontera homogénea en el metal. El scraper usa el mismo perfil
escalonado de las vanes nativas para registrar intercepciones. La resolución
del solver de carga espacial es independiente de la del mapa. El JSON final
registra `rf_geometry`, `space_charge_vanes`, la tensión de las vanes en el
solver, el máximo inicial en vacío y el residual y potencial máximo del
último paso. El residual final no certifica la convergencia de cada paso.
La opción `none` mantiene el comportamiento original en TOML antiguos.

## Inyección continua en WARP

El ejemplo CW utiliza el mapa 3D y las vanes de MIRFQ1. El modo de inyección
única sigue disponible en `configs/mirfq1_warp.toml`. Los scripts originales
de `warp_sim` no son necesarios. Se conserva la distribución transversal de
MIRFQ1 (disco uniforme y velocidades gaussianas). La fuente continua ocupa
una rebanada de espesor local `vz * dt` a partir de `injection_z_m`.

Desde la raíz del repositorio, con Accelerator Warp disponible en el entorno,
instala el paquete y ejecuta las pruebas. Para regenerar el diseño, instala
TRANSOPTR y deja `runoptr.sh` en PATH o configura `transoptr.command` en el YAML.

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
# Solo si faltan los perfiles o el mapa
python -m rfq_transop_design.design_rfq configs/mirfq1_sections.yaml
python -m rfq_pipeline --config configs/mirfq1_warp.toml warp-vanes
# Plan y ejecución CW
python -m rfq_pipeline --config configs/mirfq1_cw.toml track --dry-run
python -m rfq_pipeline --config configs/mirfq1_cw.toml track
```

El ejemplo usa protones de 30 keV, 162 MHz y 55.2 kV entre vanes. La corriente
nominal de 10 mA determina el peso de cada macropartícula mediante
`I * dt / (e * particles_per_step)`. La primera corrida usa `space_charge = false`.
Para incluir el campo propio, activa esa opción en una copia del TOML y cambia
`output_dir` para conservar la referencia. La malla 32 × 32 × 4200 corresponde
al solver de transporte. Las vanes interceptan partículas y el mapa contiene
su campo externo. Para incluir las cargas imagen de las vanes, selecciona
`space_charge_vanes = "native"` con carga espacial activa. La convergencia de ambas mallas queda por estudiar.

El seguimiento CW es serial y mantiene la malla fija en el laboratorio.
El paso respeta el límite de la malla y un mínimo de 150 pasos por periodo.
Se inyectan 4 partículas por paso durante 200 periodos, seguidos por 170
periodos de transporte sin inyección. La señal RF cubre ambos intervalos.
Son parámetros iniciales de estudio. Comprueba que la corriente de salida se
estabiliza y ajusta la duración antes de calcular eficiencias.

En `outputs/mirfq1_cw/` se guardan los siguientes archivos.

- `crossings.csv` contiene tiempo, posición y velocidad en SI, PID, dirección
  (+1 o −1), fase en grados y peso en protones por macropartícula.
- `crossings.png` muestra corriente por periodo y fases de los cruces hacia
  delante cuando se detectan cruces. Incluye los transitorios.
- `particles_final.json` resume los cruces por plano en orden directo e inverso.
  `particles_final.npz` contiene las partículas que quedan dentro del dominio.

Los cruces se interpolan entre estados consecutivos con el mismo PID. Sitúa
cada plano a más de un paso de vuelo de cualquier superficie absorbente.
Una partícula eliminada en ese mismo paso puede no registrarse. Para calcular
transmisión utiliza intervalos estacionarios y considera los cruces inversos.
El número de supervivientes al final no mide la transmisión.

GitHub Actions ejecuta las pruebas numéricas y el ejemplo ISAC2. La prueba
de deriva con 192 protones por caso se omite si falta Accelerator Warp.
Se ejecuta localmente con y sin carga espacial. La validación física de
MIRFQ1 requiere el mapa real y una corrida completa.


> **Configuración actual de salida:** `mirfq1_sections.yaml` incorpora una
> apertura suave OM de tres celdas equivalentes hasta el radio inicial del RM
> (12 mm), entre TC y FF. Sustituye UM. Pasaron las 20 pruebas y TRANSOPTR alcanzó
> 1.00423 MeV con esta apertura. Ver los resultados y comandos en la
> [guía actualizada](rfq_transop_design/README.es.md#cambio-actual-apertura-de-salida-en-tres-celdas-equivalentes).

El ancho longitudinal predeterminado de entrada es **90° completos**
(`beam.longitudinal_full_width_deg`), equivalente a ±45° respecto al centro del
bunch. A 30 keV y 162 MHz corresponde a una semilongitud de **1.850 mm**.
Se aplica al generar nuevas entradas; los resultados guardados conservan sus
condiciones originales.

La entrada MIRFQ ahora usa `beam.initialization: template_twiss`: aplica los
Twiss y emitancias x/y/z del bloque de parámetros de `mirfq1_transoptr.dat`.
Con ancho de 90° fijado, conserva alpha_z y emitancia_z y deriva beta_z.
Los valores declarados y efectivos se guardan en `beam_input.json`.
La validación corregida está en `outputs/mirfq1_twiss_validation/`; los
resultados anteriores a esta corrección usaban las dimensiones del renglón 4.

Repositorio reproducible para organizar la creación, validación y simulación de
una RFQ. La fuente de verdad del diseño ISAC2 es
[`data/designs/isac2/table1.txt`](data/designs/isac2/table1.txt), una tabla
exportada por TRANSOPTR. A partir de ella se derivan los coeficientes del modelo
de dos términos, los perfiles de las vanes, un mapa de campo externo y la
configuración de tracking para Warp.

## Secuencia paso a paso para una RFQ nueva

La [guía completa de TRANSOPTR a Warp](rfq_transop_design/README.es.md) organiza
el trabajo en dos etapas separadas y una fase posterior de beam dynamics.

### Paso 1. Generar y verificar la RFQ con TRANSOPTR

Desde la raíz del repositorio:

```bash
conda activate idp
source /home/cvalerio/work1/transoptr/transoptr-master/activate_transoptr.sh
python -m pip install -e .
python -m rfq_transop_design.design_rfq configs/mirfq1_sections.yaml
```

La instalación editable se necesita la primera vez en ese ambiente. El YAML
selecciona TRANSOPTR real, entrada de 30 keV, objetivo de 1 MeV y tolerancia del
1 %. Define RM de 4 celdas, MS, MB, MBA y MA, más transición TC, tramo sin
modulación con apertura OM y campo de borde aproximado FF. Las secciones son configurables;
la parametrización inspirada en NFSP todavía no optimiza el haz completo.

Los productos se guardan en `outputs/mirfq1_sections/`. Revisar:

- `phase_validation.json`: aceptación energética y convergencia de fase/campo;
- `rfq_sections.png`: fase, modulación, enfoque y energía por sección;
- `vane_geometry.png` y `vane_geometry.csv`: puntas ideales y detalle de salida;
- `sections.json`, `fort.75` y las tablas: entradas para la siguiente etapa.
- `beam_optics.png`, `beam_optics.csv`, `beam_phase_advance.csv` y
  `beam_optics_summary.json`: óptica del haz, máximos por sección y advertencias.
  Ver [convenciones y regeneración sin simulaciones](rfq_transop_design/README.es.md#diagnósticos-de-óptica-del-haz-con-transoptr).

El resultado comprobado fue **1.00423 MeV**. La longitud modelada de
**2.400545 m** incluye 1 cm de campo de borde después del extremo metálico.
Las 127 celdas del cuerpo, TC, tres segmentos OM y FF generan 132 registros;
FF no es una celda metálica. Los resultados se regeneraron con la nueva salida.

La [comparación de anchos longitudinales de 180° y 90°](rfq_transop_design/README.es.md#comparación-de-anchos-longitudinales-de-180-y-90)
está en `outputs/mirfq1_width_comparison/`: ambos casos dieron **1.00425 MeV**
y pasaron la verificación, conservando la geometría y carga cero.

La [comparación de corriente 0/1 mA](rfq_transop_design/README.es.md#generar-entrada-rms-y-comparar-0-ma--1-ma)
usa 0.25 mm·mrad RMS normalizados por plano y un bunch de 90°.
El comando `python -m rfq_transop_design.compare_current configs/mirfq1_sections.yaml`
genera las entradas y ejecuta ambas corridas; `--prepare-only` genera solo las entradas.
Resultados en `outputs/mirfq1_current_comparison/`. Las envolventes superan la
apertura con esta entrada; la convergencia numérica no demuestra transmisión.

### Paso 2. Construir las vanes 3D y preparar el campo en Warp

```bash
python -m rfq_pipeline --config configs/mirfq1_warp.toml warp-vanes --dry-run
python -m rfq_pipeline --config configs/mirfq1_warp.toml warp-vanes
```

Ejecutar en `idp`. `warp-vanes` convierte los perfiles a metros, genera cuatro
sólidos triangulados cerrados hasta el final de OM, los instala en Warp con
**±27.6 kV** y resuelve el campo DC con `MultiGrid3D`. FF permanece sin metal.
La configuración define radio de punta, cuerpo de la vane, dominio y malla.

Los productos se guardan en `outputs/mirfq1_warp/`: `vanes_3d.png`, cuatro mallas
STL/NPZ, `vanes_manifest.json`, `fieldmap.h5`, `warp_preparation.json` y gráficas
del campo y su comparación con el diseño. La importación de Warp usa su modo
serial para evitar MPI en esta ejecución local.

**La construcción y solución DC están implementadas.** El campo regenerado con OM convergió
con residual de 0.000842 V y tiene una diferencia RMS de aproximadamente 14.15 % frente al diseño de dos términos;
falta estudiar convergencia y geometría antes de considerar equivalente el
resultado físico. El comando antiguo `vanes` sigue generando únicamente perfiles.
La [guía detallada](rfq_transop_design/README.es.md#paso-2-generar-las-vanes-3d-y-preparar-el-campo-en-warp)
explica archivos, convenciones y límites.

### Después: beam dynamics

```bash
python -m rfq_pipeline --config configs/mirfq1_warp.toml track --dry-run
python -m rfq_pipeline --config configs/mirfq1_warp.toml track
```

Este TOML carga el mapa DC y las superficies de pérdida de las vanes. Se verificó
una prueba de inicialización y dos pasos con diez partículas, no el transporte
completo. El haz de ejemplo tiene corriente cero. La transmisión, las emitancias,
la convergencia del tracking y la equivalencia con TRANSOPTR siguen pendientes
de validación física.

## Organización y ejemplo histórico ISAC2

Las instrucciones que siguen describen principalmente el pipeline existente
sobre `data/designs/isac2/table1.txt`. Sirven para probar generación de tablas,
perfiles y mapas externos; no sustituyen el paso 2 del diseño nuevo.

Este proyecto separa deliberadamente tres cosas que antes estaban mezcladas:

1. **Entradas canónicas:** la tabla de celdas y los archivos TOML.
2. **Código reproducible:** transformaciones, validaciones y simulación.
3. **Resultados derivados:** HDF5, CSV, figuras y partículas, siempre dentro de
   `outputs/` y fuera de Git.

La tabla `table2_dans.txt` se conserva únicamente en
`data/experiments/quick_tests/`. No participa en el flujo ISAC2 salvo que se
cree de forma explícita otra configuración que la seleccione.

## Diagrama correcto del flujo

En el diagrama, `table1.txt` debe aparecer **después de TRANSOPTR**, porque es
un producto de ese programa y el contrato de entrada del resto del repositorio.
Desde esa tabla nacen dos ramas independientes: el campo analítico externo y la
geometría/solución electrostática de Warp.

```mermaid
flowchart LR
    A[Requisitos del haz y RF] --> B[Diseño y tracking en TRANSOPTR]
    B --> C[Exportar tabla canónica<br/>table1.txt]
    C --> D{Validar esquema,<br/>unidades y longitud}
    D -->|válida| E[Derivar A01, A10, k y fase]
    D -->|válida| F[Crear perfiles de las 4 vanes]
    E --> G[Mapa 3D externo<br/>modelo de dos términos]
    F --> H[Geometría 3D de vanes en Warp]
    H --> I[Aplicar +V/2 y -V/2<br/>y resolver campo DC]
    G --> J[Comparar Ez sobre el eje]
    I --> J
    J --> K{¿Error aceptable?}
    K -->|no| B
    K -->|sí| L[Aplicar dependencia RF<br/>cos(2πft + φ)]
    L --> M[Tracking de partículas en Warp]
    M --> N[Transmisión, energía,<br/>emitancia y pérdidas]
    N --> O{¿Cumple objetivos?}
    O -->|no| B
    O -->|sí| P[Diseño validado]
```

### Estado de las etapas

| Etapa | Estado en este repositorio |
|---|---|
| Ejecutar el diseño dentro de TRANSOPTR | Diseñador experimental con control de fase en `rfq_transop_design/`; requiere instalación externa de TRANSOPTR |
| Validar la tabla y convertir a SI | Implementado |
| Derivar coeficientes de dos términos | Implementado |
| Generar perfiles de vanes | Implementado |
| Construir el mapa externo 3D | Implementado |
| Validar simetrías y graficar el campo | Implementado |
| Importar un eje calculado por Warp DC y comparar | Implementado |
| Construcción y solución DC de vanes en Warp | Implementado con `warp-vanes`; falta convergencia geométrica y validación física |
| Tracking en el mapa RF externo con Warp | Implementado; debe validarse primero con `--dry-run` |
| Ejemplo de modelo subrogado de Coulomb | Incluido en `examples/surrogate_coulomb/` |

La etapa DC construye puntas semicirculares y cuerpos finitos, con tapas planas.
El residual del solucionador no sustituye la convergencia de malla, el estudio
de los extremos ni la comparación física con el diseño. `compare-fields` sigue
disponible para comparaciones del ejemplo histórico.

## Resultado verificado para `table1.txt`

La validación incluida comprueba los siguientes valores:

| Propiedad | Valor |
|---|---:|
| Filas totales | 88 |
| Celdas físicas | 87 |
| Última etiqueta | `87T` |
| Longitud final | 2.0582 m |
| Voltaje de la tabla | 41.53 kV |
| Energía síncrona inicial | 0.035 MeV |
| Energía síncrona final | 1.0167 MeV |
| SHA-256 de la tabla canónica | `024c2e5212decf899900d7ae50a29a12aabc223a795a9b18d1fea413d5a96adf` |

El hash permite detectar que alguien sustituyó la tabla aunque conserve el
mismo nombre.

## Estructura

```text
rfq_pipeline_github/
├── configs/
│   ├── isac2_quick.toml          # malla pequeña para desarrollo
│   └── isac2_production.toml     # malla fina y 100 000 partículas
├── data/
│   ├── designs/isac2/table1.txt  # entrada canónica
│   └── experiments/quick_tests/  # entradas no canónicas
├── docs/                         # contratos y notas de validación
├── examples/surrogate_coulomb/   # prueba ML independiente
├── outputs/                      # resultados regenerables, ignorados por Git
├── src/rfq_pipeline/
│   ├── design.py                 # lectura, validación y procedencia
│   ├── coefficients.py           # modelo KT de dos términos
│   ├── vanes.py                  # perfiles geométricos
│   ├── fieldmap.py               # HDF5 3D normalizado
│   ├── validation.py             # pruebas físicas básicas
│   ├── diagnostics.py            # gráficas y comparación de campos
│   ├── tracking.py               # adaptador para Warp
│   └── cli.py                    # interfaz de línea de comandos
├── tests/
├── pyproject.toml
└── environment.yml
```

## Instalación en el ambiente `warp_2`

Warp ya está instalado en ese ambiente, por lo que no se intenta descargarlo
ni reemplazarlo. Desde esta carpeta:

```bash
conda activate warp_2
python -m pip install -e .
```

El modo editable hace que los cambios en `src/` se usen inmediatamente. Para
comprobar únicamente el núcleo sin Warp:

```bash
python -m unittest discover -s tests -v
```

También se puede crear un ambiente separado para generación de tablas, mapas y
ML:

```bash
conda env create -f environment.yml
conda activate rfq_pipeline_core
```

Ese ambiente **no incluye Warp**; sirve para las etapas independientes del
simulador.

## Prueba independiente con la tabla histórica ISAC2

La configuración rápida genera un mapa pequeño y permite comprobar el flujo en
segundos:

```bash
python -m rfq_pipeline --config configs/isac2_quick.toml all
```

Equivalente con `make`:

```bash
make quick
```

Los productos aparecen en `outputs/isac2_quick/`. Deben existir, entre otros:

| Archivo | Contenido |
|---|---|
| `design_validation.json` | dimensiones, energías y resultado de validación |
| `design_provenance.json` | ruta y hash de la tabla que produjo los resultados |
| `design_si.csv` | tabla normalizada a unidades SI |
| `coefficients.csv` | A01, A10, k y fase por celda |
| `fort.75` | formato legado derivado; nunca es la fuente de verdad |
| `vane_profiles.csv` | coordenadas de las cuatro puntas |
| `vane_profiles.png` | inspección geométrica |
| `fieldmap.h5` | potencial y campo 3D comprimidos |
| `field_validation.json` | errores relativos de simetría |
| `field_diagnostics.png` | campo sobre el eje y plano `yz` |
| `pipeline_summary.json` | resumen de toda la ejecución |

Después de validar la ejecución rápida se puede construir el mapa fino:

```bash
python -m rfq_pipeline --config configs/isac2_production.toml all
```

La malla de producción solicitada es aproximadamente `101 × 101 × 4117`. El
HDF5 almacena los ejes una sola vez y comprime los campos por bloques; no crea
un `DataFrame` con una fila por punto ni duplica un `pickle` de varios GB.

## Comandos del pipeline para la tabla histórica ISAC2

```bash
# 1. Tabla y procedencia
python -m rfq_pipeline --config configs/isac2_quick.toml validate-design

# 2. Coeficientes
python -m rfq_pipeline --config configs/isac2_quick.toml coefficients

# 3. Perfiles geométricos
python -m rfq_pipeline --config configs/isac2_quick.toml vanes

# 4. Campo externo 3D
python -m rfq_pipeline --config configs/isac2_quick.toml fieldmap

# 5. Validaciones y gráficas
python -m rfq_pipeline --config configs/isac2_quick.toml validate-field
python -m rfq_pipeline --config configs/isac2_quick.toml plot-field
```

Ejecutar por etapas facilita identificar si un cambio provino de TRANSOPTR, de
los coeficientes, de la geometría o de Warp.

## Qué significa cada parte de la tabla

El lector conserva todas las columnas, pero el núcleo utiliza principalmente:

| Columna | Interpretación | Unidad de entrada |
|---|---|---|
| `Cell` | número/etiqueta de celda; `0` es condición inicial | — |
| `V` | voltaje de diseño | kV |
| `Wsyn` | energía síncrona | MeV |
| `Phi` | fase síncrona | grados |
| `a` | apertura mínima | cm |
| `m` | modulación | adimensional |
| `L` | longitud de celda | cm |
| `Z` | extremo acumulado de la celda | cm |
| `A10` | coeficiente incluido por TRANSOPTR | adimensional |

`design_si.csv` cambia longitudes a metros y mantiene nombres con la unidad en
el encabezado. La fila `Cell=0` se usa como condición inicial; no se cuenta
como celda física ni produce una oscilación adicional de las vanes.

## Modelo físico del campo externo

Para cada celda física se usa

```text
k = π/L
A10 = (m² - 1) / [m² I0(k a) + I0(k m a)]
A01 = [1 - A10 I0(k a)] / a²
```

El potencial normalizado por 1 V de diferencia intervane es

```text
Φ(x,y,z) = 1/2 [A01(z)(x²-y²) + A10(z) I0(k(z)r) cos(ψ(z))]
E = -∇Φ
```

La fase suma exactamente `π` radianes por celda. Los coeficientes se
interpolan sobre la malla longitudinal regular. El archivo conserva tanto el
`A10` derivado de la geometría como `a10_transoptr`, para que la diferencia sea
visible y pueda estudiarse; no se reemplaza silenciosamente uno por otro.

### Convención de voltaje

`V_intervane` es la diferencia entre una familia de vanes y la familia
opuesta. Para una solución DC coherente se debe aplicar:

```text
vanes x: +V_intervane/2
vanes y: -V_intervane/2
```

Así, para `V_intervane = 41.53 kV`, cada familia está a `±20.765 kV`. Aplicar
`+41.53 kV` y `-41.53 kV` produciría una diferencia de `83.06 kV` y duplicaría
el campo.

El mapa HDF5 guarda `E_normalized` en `V/m por V_intervane`. En tracking se
reconstruye el campo temporal con

```text
E(x,y,z,t) = V_intervane cos(2π f t + φ) E_normalized(x,y,z)
```

La configuración actual usa `f = 162 MHz` y `V_intervane = 41.53 kV`.

## Formato de `fieldmap.h5`

```text
/axes/x_m
/axes/y_m
/axes/z_m
/fields/phi_per_v
/fields/ex_vpm_per_v
/fields/ey_vpm_per_v
/fields/ez_vpm_per_v
```

Los campos tienen orden `(nx, ny, nz)`. Los atributos del archivo registran
las unidades, el orden de ejes y la convención de voltaje. La validación prueba
que no haya `NaN` o infinitos y verifica las simetrías esperadas:

- `Ex` impar respecto a `x`;
- `Ey` impar respecto a `y`;
- `Ez` par respecto a `x` y a `y`.

Estas pruebas detectan varios errores de forma, orden de ejes y signo, pero no
sustituyen la comparación contra la solución 3D de las vanes.

## Comparación con el campo DC de Warp

La solución DC debe exportar un CSV sobre el eje con dos columnas:

```csv
z_m,ez_vpm_per_v
0.0000,0.0
0.0005,12.3
```

El campo tiene que estar dividido por el **mismo** `V_intervane` usado en Warp.
Entonces se ejecuta:

```bash
python -m rfq_pipeline \
  --config configs/isac2_production.toml \
  compare-fields ruta/al/warp_dc_axis.csv
```

Se generan `field_comparison.png` y `field_comparison.json`. La figura compara
la forma normalizada y el JSON reporta RMSE, correlación y amplitudes antes de
normalizar. Conviene inspeccionar ambas cosas: una correlación alta puede
ocultar un error de factor dos en el voltaje.

## Tracking con Warp

Antes de reservar memoria o mover partículas, revisar el plan:

```bash
python -m rfq_pipeline \
  --config configs/isac2_production.toml \
  track --dry-run
```

El reporte incluye tamaño del campo, velocidad inicial, `dt`, número de pasos,
ciclos RF y memoria aproximada para los tres componentes. Si es coherente:

```bash
python -m rfq_pipeline \
  --config configs/isac2_production.toml \
  track
```

La configuración de producción usa 100 000 macropartículas. El número de
partículas no cambia el mapa externo: cambia el muestreo del haz, la memoria de
partículas y, si se activa, el ruido/costo de la carga espacial. Se recomienda
esta progresión antes de una corrida final:

```text
1 000 → 10 000 → 30 000 → 100 000 partículas
```

Comparar en cada nivel transmisión, energía final, emitancia y pérdidas. Usar
100 000 sólo cuando el cambio de 30 000 a 100 000 sea menor que la tolerancia
física definida para el estudio.

Advertencias del adaptador actual:

- inyecta un solo haz uniforme en disco, no una distribución casada completa;
- `space_charge = false` por defecto para aislar primero el campo externo;
- instala las superficies de pérdida cuando `[tracking]` incluye `geometry_manifest`, como en `mirfq1_warp.toml`; las configuraciones históricas no las incluyen;
- la configuración rápida tiene una malla longitudinal deliberadamente gruesa
  y no debe usarse para resultados físicos finales.

Por ello, una corrida exitosa es una prueba de integración, no una validación
final de la RFQ.

## Configuración reproducible

No edite números dentro de los módulos Python. Copie uno de los TOML y cambie
allí los parámetros. Por ejemplo:

```bash
cp configs/isac2_production.toml configs/mi_estudio.toml
```

Las secciones son:

- `[project]`: nombre y directorio de salida;
- `[design]`: tabla canónica y valores esperados;
- `[vanes]`: resolución longitudinal del perfil;
- `[field]`: límites, pasos, bloques HDF5 y tolerancia de simetría;
- `[tracking]`: partículas, semilla, haz, RF, paso y malla de Warp.

Cada estudio debe usar un `output_dir` diferente para evitar confundir
resultados de mallas o voltajes distintos.

## Modelo subrogado de Coulomb

El ejemplo previo de ML está preservado como un proyecto autocontenido en
[`examples/surrogate_coulomb/`](examples/surrogate_coulomb/README.es.md). Incluye:

- esfera uniforme, gaussiana 3D y proyección espacial tipo KV;
- estudio de convergencia con el número de macropartículas;
- generación del dataset;
- entrenamiento y gráfica de paridad;
- predicción y gráfica de `Ey` sobre el eje `y` usando sólo el subrogado.

En ese ejemplo, una fila del **dataset** es una configuración física completa,
no una partícula. Las siete entradas describen geometría, carga y tres tamaños;
las diez salidas son nueve valores de campo en sondas y el potencial central.
El número de macropartículas se usa internamente para calcular cada etiqueta.

El subrogado de Coulomb y el flujo RFQ están separados porque resuelven
problemas diferentes. Para integrarlos en una fase posterior, el contrato
correcto será: estado compacto del haz/elemento → campo o métricas predichas,
siempre acompañado por un conjunto de prueba independiente y comparación con
Warp.

## Pruebas y criterio mínimo antes de aceptar un cambio

```bash
python -m unittest discover -s tests -v
python -m rfq_pipeline --config configs/isac2_quick.toml all
python -m rfq_pipeline --config configs/isac2_quick.toml track --dry-run
```

Un cambio no debe aceptarse si ocurre cualquiera de estos casos:

- cambia la tabla canónica sin actualizar la procedencia y justificarlo;
- falla el número de celdas o la longitud esperada;
- aparecen valores no finitos;
- se rompen las simetrías del campo;
- cambia la convención de voltaje sin convertir los datos antiguos;
- se versiona un resultado pesado que puede regenerarse.

GitHub Actions ejecuta las pruebas y el flujo rápido en cada `push` y *pull
request*. Warp no se ejecuta en CI porque requiere el ambiente especializado.

## Preparación para GitHub

Los archivos grandes ya están excluidos mediante `.gitignore`. Antes del primer
commit:

```bash
git status
find . -type f -size +95M -print
git add .
git status
git commit -m "Initial reproducible RFQ pipeline"
```

Después de crear un repositorio vacío en GitHub:

```bash
git remote add origin git@github.com:USUARIO/NOMBRE.git
git push -u origin main
```

GitHub bloquea archivos mayores de 100 MiB en Git normal; los mapas HDF5,
partículas, modelos y `pickle` deben permanecer en `outputs/`, en almacenamiento
de artefactos o, si realmente deben versionarse, en Git LFS. Véase la
[documentación oficial de archivos grandes de GitHub](https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github).

Antes de publicar también falta elegir una licencia compatible con el código y
con Warp. No se añadió una licencia automáticamente porque esa decisión depende
del propietario y de las condiciones de las dependencias.

## Problemas frecuentes

### `No module named rfq_pipeline`

Ejecute `python -m pip install -e .` desde la raíz del repositorio o use
temporalmente `PYTHONPATH=src`.

### `Warp no está disponible`

Active `warp_2` y confirme:

```bash
python -c "import warp; print(warp.__file__)"
```

### El campo tiene el doble de amplitud

Revise la convención `±V_intervane/2`. No use `±V_intervane` en las vanes.

### La fase RF termina antes que el tracking

No construya una señal con un número fijo de muestras. El adaptador calcula
`steps + 2` tiempos usando exactamente el `dt` de la corrida.

### Cambié `table1.txt` y no sé qué resultados son válidos

Borre sólo la carpeta específica bajo `outputs/` y regenérela. Compare el hash
de `design_provenance.json` con el de la nueva tabla.
