---
name: verify
description: Comprueba cambios en KomaMRI.jl ejecutando los tests de los paquetes afectados. Úsala antes de dar por terminado cualquier cambio en código Julia o en Project.toml.
---

# Verificar un cambio en KomaMRI.jl

## 1. Ver qué cambió

```bash
git status --short
git diff --name-only origin/master...HEAD
```

## 2. Elegir los tests

| Cambió algo en | Prueba |
|---|---|
| `KomaMRIBase/` | `KomaMRIBase`, `KomaMRIFiles`, `KomaMRICore`, `KomaMRIPlots`, `KomaMRI` |
| `KomaMRICore/` | `KomaMRICore`, `KomaMRI` |
| `KomaMRIFiles/` | `KomaMRIFiles`, `KomaMRI` |
| `KomaMRIPlots/` | `KomaMRIPlots`, `KomaMRI` |
| `src/`, `test/`, `Project.toml` | `KomaMRI` |

Si solo cambió documentación, no hacen falta tests: dilo.

## 3. Ejecutarlos

En la sesión persistente de Julia, desde la raíz:

```julia
using Pkg; Pkg.test("KomaMRIBase"; julia_args=`--threads=4`)
```

Sin sesión persistente (requiere Julia 1.12 o posterior):

```bash
julia --project=. -e 'using Pkg; Pkg.test("KomaMRIBase"; julia_args=`--threads=4`)'
```

En Linux sin pantalla, antepón `xvfb-run -a` para `KomaMRIPlots` y `KomaMRI`.

## 4. Si cambió la física de la simulación

Los tests de `KomaMRICore` comparan contra JEMRIS y OrdinaryDiffEq. No subas
tolerancias ni cambies señales de referencia para que un test pase: pregunta antes.

## 5. Informe

Termina con dos listas: **comprobado** (paquete y número de tests) y **no
comprobado**. Indica siempre si no se probó en GPU o no se abrió la interfaz
gráfica (`KomaUI`, que necesita Electron).
