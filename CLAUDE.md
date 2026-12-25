@AGENTS.md

# Notas para Claude Code en este fork

Lo anterior (`AGENTS.md`) viene del proyecto original. Además:

- Responde en español, con palabras simples y analogías cuando ayuden.
- Antes de dar un cambio por terminado, usa la skill `/verify`.
- Las ramas nuevas usan el prefijo `claude/`, no `codex/`.
- Si no hay una sesión persistente de Julia disponible, usa un proceso nuevo y dilo.
- Este es un fork: puede estar atrasado respecto de `JuliaHealth/KomaMRI.jl`.
  Compruébalo antes de investigar un error o proponer un pull request.

## Trampas conocidas

- El escalar va a la izquierda: `α * seq`. `seq *= α` con `α` complejo falla.
- `α * seq` con `α` real escala los gradientes; con `α` complejo escala RF y ADC.
