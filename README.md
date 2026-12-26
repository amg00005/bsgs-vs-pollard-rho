[English](README.en.md) · **Español**

<p align="center"><img src="assets/cabecera.svg" alt="Tortuga y liebre en una curva con forma de rho" width="100%"></p>

# BSGS frente a Pollard Rho

Dos formas de resolver el logaritmo discreto: hallar `x` en `g^x = h (mod p)`. Una gasta memoria y la otra no. Trabajo de Criptografía (UAX).

**Autora:** Amaia Martín Grande

**[Abrir la demo en el navegador](https://amg00005.github.io/bsgs-vs-pollard-rho/)**

[![Vista previa de la demo](assets/demo.png)](https://amg00005.github.io/bsgs-vs-pollard-rho/)

## Los algoritmos

- **BSGS (Baby-step Giant-step):** guarda una tabla de √N números y busca una coincidencia.
- **Pollard Rho con Floyd:** una tortuga y una liebre recorren la misma secuencia hasta encontrarse. Apenas usa memoria.
- **Pollard Rho con Brent:** detecta el mismo ciclo con menos cálculos. Hay una versión con 20 particiones.

## Resultados con un primo de 24 bits

| | Memoria | Evaluaciones de paso (media de 50) |
|---|---|---|
| BSGS | 378 KB | No aplica |
| Rho con Floyd | 0,8 KB | 12.302 |
| Rho con Brent | 0,8 KB | 5.400 |
| Rho con Brent, 20 particiones | No medida | 5.134 |

BSGS usó 489 veces más memoria. Los primos y los puntos de partida son aleatorios, así que las cifras cambian en cada ejecución.

![Memoria de cada algoritmo](graficas/grafica_memoria.png)

![Pasos de cada algoritmo](graficas/grafica_pasos.png)

## Cómo ejecutarlo

```bash
pip install matplotlib
python bsgs_vs_pollard_rho.py
```

Las gráficas se guardan en `graficas/`.
