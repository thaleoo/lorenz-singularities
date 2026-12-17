# ¿Se puede formalizar en Lean la prueba de Im D ≠ 0 para AB?

Evaluación del 11 de diciembre de 2026. Resumen: **es posible, pero no a corto
plazo**. La formalización completa es un proyecto de varios meses de alguien con
experiencia en Lean y Mathlib. Una versión parcial (álgebra exacta y enunciado con
hipótesis explícitas) es realista en semanas. Para el preprint, lo razonable es
publicar el código como ciencia reproducible y dejar la formalización como trabajo
futuro.

## De qué está hecha la prueba

| Pieza | Qué es | Dificultad en Lean |
|---|---|---|
| Recursión de la psi-serie | Álgebra exacta en ℚ(i)[D][u]; reproduce la Tabla 1 de V&S | Baja. Se puede calcular con racionales exactos y comprobar por evaluación. |
| Lema 3.1 de V&S | Cota del grado en η de los coeficientes | Media. Es una inducción sobre la recursión; hay que formalizar el argumento del artículo. |
| Teorema 4.6 de V&S | Una psi-serie que converge uniformemente resuelve el sistema | Alta. Necesita series de funciones con log, derivación término a término en un sector y continuación analítica. Mathlib tiene la base (funciones analíticas, series de potencias), pero no este resultado. |
| Prueba de Krawczyk | Existencia y unicidad del cero en una caja | Media. Se puede reformular como contracción y usar el punto fijo de Banach, que ya está en Mathlib (no hace falta Brouwer). |
| Pasos de Taylor validados | Encierro del flujo con un mayorante escalar W' = 29W + W² | Alta. Hay que formalizar el método de mayorantes para EDO analíticas en tiempo complejo; Mathlib tiene Picard–Lindelöf en tiempo real, pero no esto. |
| Cota de la cola | Recursión mayorante e inducción geométrica | Media. Es aritmética con desigualdades, pero larga. |
| El cálculo en sí | Miles de operaciones con bolas de 400 bits | Alta en el kernel de Lean. Con `native_decide` es viable, pero entonces se confía en el compilador, lo que debilita la garantía. |

## Qué hay ya disponible

- **Lean 4.** Hay bibliotecas de aritmética de intervalos verificada: `girving/interval`
  (flotantes de software con redondeo conservador, intervalos y cajas complejas) y
  `LeanCert` (cotas de funciones elementales y raíces). Ninguna, hasta donde vi,
  resuelve EDO ni maneja series de Taylor validadas. La precisión de `girving/interval`
  es de 64 bits de mantisa; nuestra prueba usa 400 bits, aunque el margen
  (|Im D| ≈ 472) sugiere que con una precisión mucho menor y radios más grandes
  también podría cerrar. No lo he comprobado.
- **Isabelle/HOL.** Fabian Immler verificó en Isabelle los cálculos de la prueba de
  Tucker sobre el atractor de Lorenz (*A Verified ODE Solver and the Lorenz
  Attractor*, J. Automated Reasoning 61 (2018) 73–111, doi 10.1007/s10817-017-9448-y).
  Su solucionador de EDO está en el Archive of Formal Proofs. La continuación en
  tiempo complejo se puede escribir como una EDO real en ℝ⁶ a lo largo de cada
  segmento, así que esa parte podría reutilizar esa infraestructura. Es el
  precedente más cercano; también muestra la escala del esfuerzo (fue un trabajo de
  doctorado).

## Rutas posibles

1. **Solo álgebra en Lean (días a 2 semanas).** Implementar la recursión con
   coeficientes exactos, comprobar la Tabla 1 de V&S y la cancelación en m = 2, y
   enunciar el Lema 3.1 para grados pequeños. Es útil como verificación
   independiente del código Python y Rust.
2. **Enunciado completo con hipótesis (1 a 3 meses).** Enunciar el Teorema 1 en Lean
   con el Teorema 4.6 de V&S y la corrección del integrador como axiomas explícitos, y
   verificar las condiciones de Krawczyk con `native_decide`. Deja claro qué se
   confía y qué se prueba.
3. **Formalización completa (6 a 12 meses o más).** Incluye el Teorema 4.6, el
   método de mayorantes y una aritmética de bolas verificada con la precisión
   necesaria. Es un proyecto de investigación por sí mismo, quizá en colaboración con
   alguien de la comunidad de Mathlib.
4. **Alternativa en Isabelle.** Reutilizar el solucionador de Immler para la órbita y
   la continuación, y formalizar aparte la psi-serie. Ahorra trabajo en la parte
   numérica, pero cambia de asistente.

## Recomendación

Para este preprint: no formalizar. Publicar el código como repositorio
reproducible (esta carpeta), con la prueba en Python y python-flint, y mencionar la
formalización como trabajo futuro, como ya dice la sección de discusión. Si se quiere
avanzar en Lean, empezar por la ruta 1, que es barata y aporta una comprobación
independiente.
