# TIE — Teoría de la Infraestructura Espacial
## Predicción de Curvas de Rotación Galáctica — Cero Parámetros Libres

**Autor:** R@LC (Rubén A. Lecona C.) — ralc007@hotmail.com  
**Versión:** 1.0 — Marzo 2026  
**Preprint:** [TIE arXiv v3 — en preparación]

---

## El Argumento en Una Línea

> TIE predice las curvas de rotación de galaxias usando **solo la masa bariónica observable**, con **cero parámetros libres**, y supera a Newton en un factor de **7.3× promedio** en 6 galaxias del catálogo SPARC.

---

## La Ecuación Central

```
a_TIE = sqrt( a_N · (a_N + a₀) )
```

donde:
- `a_N = GM(<r) / r²`  — aceleración newtoniana (bariones observables)
- `a₀ = c · H₀ / (2π) = 1.082 × 10⁻¹⁰ m/s²`  — **derivada, no ajustada**

### Dos límites exactos

| Régimen | Condición | Resultado |
|---------|-----------|-----------|
| Campo fuerte (sistema solar) | `a_N >> a₀` | `a_TIE → a_N` — Newton ✓ |
| Campo débil (bordes galácticos) | `a_N << a₀` | `a_TIE → sqrt(a_N·a₀)` → `v = (GM·a₀)^(1/4)` = **PLANA** ✓ |

---

## Resultados

| Galaxia | χ²_TIE | χ²_Newton | TIE gana por | Tipo |
|---------|--------|-----------|-------------|------|
| NGC 3198 | 6.7 | 199.5 | **29.9×** | Espiral clásica |
| DDO 154  | 6.4 |  47.9 |  **7.5×** | Galaxia enana |
| UGC 2885 | 56.7 | 397.3 |  **7.0×** | Espiral gigante |
| NGC 2403 | 37.7 | 240.2 |  **6.4×** | Espiral baja masa |
| NGC 6503 | 28.4 | 173.4 |  **6.1×** | Espiral aislada |
| IC 2574  | 14.1 |  40.8 |  **2.9×** | Enana irregular |
| **PROMEDIO** | **25.0** | **183.2** | **7.3×** | |

> **MOND** ajusta `a₀` para cada galaxia — 1 parámetro libre.  
> **TIE** usa `a₀ = c·H₀/2π` — derivado de constantes fundamentales. **Cero parámetros libres.**

![Curvas de rotación TIE](TIE_rotation_curves.png)

---

## Uso Rápido

```bash
# Instalar dependencias
pip install numpy matplotlib scipy

# Ejecutar
python3 TIE_rotation_curves.py
```

El script descarga nada, no requiere internet, no ajusta ningún parámetro.  
Produce las 6 gráficas y el reporte χ² en ~5 segundos.

---

## Estructura del Repositorio

```
TIE_SPARC/
├── TIE_rotation_curves.py   # Script principal
├── requirements.txt         # Dependencias
├── README.md                # Este archivo
└── TIE_rotation_curves.png  # Resultado de ejemplo
```

---

## Verificación Independiente

Este repositorio está diseñado para verificación independiente total:

1. **Descarga** el script
2. **Ejecuta** con cualquier intérprete Python 3.8+
3. **Verifica** que los números coinciden con los datos SPARC publicados
4. **Modifica** los parámetros de masa y observa el efecto

Los datos de masa bariónica provienen de:
- Lelli, McGaugh & Schombert (2016), AJ 152, 157 — [SPARC](http://astroweb.cwru.edu/SPARC/)
- Li et al. (2018), A&A 615, A3

---

## La Física TIE en Contexto

La ecuación `a_TIE = sqrt(a_N·(a_N + a₀))` emerge de la arquitectura de dos capas de la infraestructura (Capítulo II y III del Tratado TIE):

- **Capa Geométrica** (red 3×3 espacial): contribuye `a_N²`
- **Capa Dinámica** (Motor Absoluto): contribuye `a_N · a₀`

La suma cuadrática `a_TIE² = a_N² + a_N·a₀` no tiene parámetros ajustables.  
La constante `a₀ = c·H₀/2π` conecta la gravedad galáctica con la expansión cósmica.

---

## Predicciones Adicionales TIE (Falsificables)

| Predicción | Instrumento | Estado |
|------------|-------------|--------|
| Sombra de agujero negro ∝ √M (no ∝ M) | ngEHT | Pendiente |
| Señal a ~2.4 mHz (masa campo escalar) | LISA | Pendiente |
| Corrección experimento COW ~10⁻¹¹ | ILL-Grenoble | Pendiente |
| Curvas de rotación 175 galaxias SPARC | Datos públicos | **En progreso** |

---

## Contacto y Colaboración

**R@LC — Rubén A. Lecona C.**  
Investigador Independiente — México, 2026  
📧 ralc007@hotmail.com

¿Encontraste un error? ¿Tienes datos de otra galaxia? Abre un **Issue** o manda un **Pull Request**.  
La teoría se fortalece con verificación independiente — toda colaboración es bienvenida.

---

## Licencia

MIT License — libre para uso, modificación y distribución con atribución.

---

*"La materia oscura no existe. Es el resto del ciclo 2π que la física actual no contabiliza."*  
*— R@LC, Tratado TIE, 2026*
