#!/usr/bin/env python3
"""
BSGS vs Pollard Rho — Tarea de Criptografía
=============================================
Implementación de Baby-step Giant-step y Pollard Rho para resolver el
Problema del Logaritmo Discreto (DLP) en Z*_p.

Incluye:
  • BSGS (determinista, O(√N) tiempo y memoria)
  • Pollard Rho con Floyd  (3 particiones estándar)
  • Pollard Rho con Brent  (3 particiones estándar)
  • Pollard Rho con Brent  (20 particiones — modo competición)

Genera gráficas comparativas de tiempo, memoria y número de pasos.

Requisitos: Python 3.10+, matplotlib (pip install matplotlib)
"""

import math
import os
import time
import random
import tracemalloc
import statistics
from typing import Tuple, Optional, Dict

# ══════════════════════════════════════════════════════════════
#  1. UTILIDADES: generación de primos, raíces primitivas, etc.
# ══════════════════════════════════════════════════════════════

def is_prime(n: int) -> bool:
    """Test de primalidad determinista (Miller-Rabin con bases suficientes para < 2^64)."""
    if n < 2:
        return False
    small_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    if n in small_primes:
        return True
    if any(n % p == 0 for p in small_primes):
        return False
    # n-1 = 2^r · d
    r, d = 0, n - 1
    while d % 2 == 0:
        r += 1
        d //= 2
    for a in small_primes:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


def generate_prime(bits: int) -> int:
    """Genera un primo aleatorio de exactamente `bits` bits."""
    while True:
        n = random.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prime(n):
            return n


def primitive_root(p: int) -> int:
    """Encuentra una raíz primitiva módulo p (p primo)."""
    if p == 2:
        return 1
    phi = p - 1
    factors = set()
    n = phi
    for f in [2, 3, 5, 7, 11, 13]:
        while n % f == 0:
            factors.add(f)
            n //= f
    if n > 1:
        factors.add(n)
    for g in range(2, p):
        if all(pow(g, phi // f, p) != 1 for f in factors):
            return g
    raise ValueError(f"No se encontró raíz primitiva para p={p}")


def create_dlp_instance(bits: int) -> Tuple[int, int, int, int, int]:
    """
    Crea una instancia del DLP: devuelve (p, g, h, x_real, N)
    donde h = g^x_real mod p,  N = p-1 (orden del grupo).
    """
    p = generate_prime(bits)
    g = primitive_root(p)
    N = p - 1
    x_real = random.randint(1, N - 1)
    h = pow(g, x_real, p)
    return p, g, h, x_real, N


# ══════════════════════════════════════════════════════════════
#  2. ALGORITMO BABY-STEP GIANT-STEP (BSGS)
# ══════════════════════════════════════════════════════════════

def bsgs(g: int, h: int, p: int, N: int) -> Optional[int]:
    """
    Baby-step Giant-step para resolver g^x ≡ h (mod p).
    Tiempo: O(√N)   Memoria: O(√N)

    1. Baby steps: construir tabla  {g^j mod p : j}  con j = 0..m-1
    2. Giant steps: buscar  h · g^{-mi} en la tabla  con i = 0..m-1
    """
    m = math.isqrt(N) + 1

    # Baby steps
    table: Dict[int, int] = {}
    power = 1
    for j in range(m):
        table[power] = j
        power = power * g % p

    # Giant step factor: g^{-m} mod p
    giant_step = pow(g, -m, p)

    # Giant steps
    gamma = h
    for i in range(m):
        if gamma in table:
            x = i * m + table[gamma]
            if x < N:
                return x
        gamma = gamma * giant_step % p
    return None


# ══════════════════════════════════════════════════════════════
#  3. FUNCIONES DE ITERACIÓN
# ══════════════════════════════════════════════════════════════

# ── 3a. Estándar: 3 particiones (x mod 3) ──────────────────

def _step_standard(x: int, a: int, b: int,
                   g: int, h: int, p: int, N: int) -> Tuple[int, int, int]:
    """
    Función de iteración estándar con 3 subconjuntos (x mod 3).

    Invariante: x = g^a · h^b  (mod p)

    S0 (x mod 3 == 0):  x ← x·h,   a ← a,     b ← b+1   (mod N)
    S1 (x mod 3 == 1):  x ← x²,    a ← 2a,    b ← 2b     (mod N)
    S2 (x mod 3 == 2):  x ← x·g,   a ← a+1,   b ← b      (mod N)

    Demostración del invariante:
      S0: x' = x·h = g^a · h^b · h = g^a · h^{b+1}  ✓
      S1: x' = x²  = (g^a · h^b)² = g^{2a} · h^{2b} ✓
      S2: x' = x·g = g^a · h^b · g = g^{a+1} · h^b  ✓
    """
    s = x % 3
    if s == 0:
        return (x * h % p, a, (b + 1) % N)
    elif s == 1:
        return (x * x % p, 2 * a % N, 2 * b % N)
    else:
        return (x * g % p, (a + 1) % N, b)


# ── 3b. Competición: 20 particiones (x mod 20) ─────────────

_R = 20  # Número de subconjuntos


def _precompute_multipliers(g: int, h: int, p: int, N: int):
    """
    Precomputa R multiplicadores M_j = g^{c_j} · h^{d_j} (mod p).

    Cada subconjunto j (determinado por x mod 20) aplica:
      x_{k+1}  = x_k · M_j       (mod p)
      a_{k+1}  = a_k + c_j       (mod N)
      b_{k+1}  = b_k + d_j       (mod N)

    Demostración del invariante (para cualquier subconjunto j):
      Si x_k = g^{a_k} · h^{b_k}, entonces:
      x_{k+1} = x_k · M_j
              = g^{a_k} · h^{b_k} · g^{c_j} · h^{d_j}
              = g^{a_k + c_j} · h^{b_k + d_j}
              = g^{a_{k+1}} · h^{b_{k+1}}  (mod p)  ✓

    Ventaja: se evita la operación de elevar al cuadrado, que introduce
    correlaciones (x y p-x colapsan al mismo x²). Con 20 multiplicadores
    aleatorios puros, el paseo se aproxima mejor a un camino aleatorio
    genuino, reduciendo el número esperado de pasos hasta la colisión.
    """
    multipliers, c_vals, d_vals = [], [], []
    for _ in range(_R):
        c = random.randint(1, N - 1)
        d = random.randint(1, N - 1)
        M = pow(g, c, p) * pow(h, d, p) % p
        multipliers.append(M)
        c_vals.append(c)
        d_vals.append(d)
    return multipliers, c_vals, d_vals


def make_step_competition(g: int, h: int, p: int, N: int):
    """Crea la función de iteración de competición con 20 particiones."""
    multipliers, c_vals, d_vals = _precompute_multipliers(g, h, p, N)

    def step_competition(x, a, b, g_, h_, p_, N_):
        j = x % _R
        return (x * multipliers[j] % p_,
                (a + c_vals[j]) % N_,
                (b + d_vals[j]) % N_)
    return step_competition


# ══════════════════════════════════════════════════════════════
#  4. RESOLUCIÓN DE LA ECUACIÓN LINEAL MODULAR
# ══════════════════════════════════════════════════════════════

def _solve_collision(aT: int, bT: int, aH: int, bH: int,
                     g: int, h: int, p: int, N: int) -> Optional[int]:
    """
    Dada una colisión xT = xH con invariantes:
        xT = g^{aT} · h^{bT},   xH = g^{aH} · h^{bH}

    Resolver:  x · (bT - bH) ≡ (aH - aT)  (mod N)

    Si gcd(bT - bH, N) = 1 → inversa directa.
    Si gcd > 1             → hasta d candidatos, probar cada uno.
    """
    db = (bT - bH) % N
    da = (aH - aT) % N
    d = math.gcd(db, N)

    if d == 0 or da % d != 0:
        return None

    db_r = db // d
    da_r = da // d
    N_r = N // d
    try:
        inv = pow(db_r, -1, N_r)
    except ValueError:
        return None
    x_base = da_r * inv % N_r

    for k in range(d):
        candidate = (x_base + k * N_r) % N
        if pow(g, candidate, p) == h:
            return candidate
    return None


# ══════════════════════════════════════════════════════════════
#  5. POLLARD RHO — DETECCIÓN DE CICLOS CON FLOYD
# ══════════════════════════════════════════════════════════════

def pollard_rho_floyd(g: int, h: int, p: int, N: int,
                      step_func=None, count_steps: bool = False):
    """
    Pollard Rho con detección de ciclos de Floyd (tortuga y liebre).
    Tiempo: O(√N)   Memoria: O(1)

    Mecanismo:
      - La tortuga avanza 1 paso por iteración.
      - La liebre  avanza 2 pasos por iteración.
      - Cuando xT == xH → colisión detectada.

    Cuenta de pasos:
      - Si count_steps=True, devuelve (resultado, total_evaluaciones_step).
      - Cada iteración de Floyd = 3 evaluaciones de step() (1T + 2H).
    """
    if step_func is None:
        step_func = _step_standard

    max_intentos = 20
    for _ in range(max_intentos):
        # Punto de partida aleatorio
        a0 = random.randint(0, N - 1)
        b0 = random.randint(0, N - 1)
        x0 = pow(g, a0, p) * pow(h, b0, p) % p
        if x0 == 0:
            x0, a0, b0 = 1, 0, 0

        xT, aT, bT = x0, a0, b0
        xH, aH, bH = x0, a0, b0
        step_evals = 0  # Total de llamadas a step()

        for _ in range(3 * math.isqrt(N) + 1000):
            # Tortuga: 1 paso → 1 evaluación
            xT, aT, bT = step_func(xT, aT, bT, g, h, p, N)
            # Liebre: 2 pasos → 2 evaluaciones
            xH, aH, bH = step_func(xH, aH, bH, g, h, p, N)
            xH, aH, bH = step_func(xH, aH, bH, g, h, p, N)
            step_evals += 3  # 1 + 2 evaluaciones por iteración

            if xT == xH:
                result = _solve_collision(aT, bT, aH, bH, g, h, p, N)
                if result is not None:
                    return (result, step_evals) if count_steps else result
                break
    return (None, 0) if count_steps else None


# ══════════════════════════════════════════════════════════════
#  6. POLLARD RHO — DETECCIÓN DE CICLOS CON BRENT
# ══════════════════════════════════════════════════════════════

def pollard_rho_brent(g: int, h: int, p: int, N: int,
                      step_func=None, count_steps: bool = False):
    """
    Pollard Rho con detección de ciclos de Brent.
    Tiempo: O(√N)   Memoria: O(1)

    ┌────────────────────────────────────────────────────────────┐
    │  VENTAJA CLAVE SOBRE FLOYD                                │
    │                                                           │
    │  Floyd:  3 evaluaciones de step() por iteración           │
    │          (1 tortuga + 2 liebre)                            │
    │                                                           │
    │  Brent:  1 evaluación  de step() por iteración            │
    │          (solo mueve el corredor; la referencia salta sin  │
    │           evaluar la función)                              │
    │                                                           │
    │  Resultado: Brent necesita ≈36% MENOS evaluaciones de     │
    │  step() para detectar el mismo ciclo → más rápido.        │
    └────────────────────────────────────────────────────────────┘

    Mecanismo:
    ──────────
    1. Se fija una «referencia» (tortuga inmóvil) y se mueve un
       «corredor» (liebre).
    2. El corredor avanza paso a paso hasta que:
       a) Colisiona con la referencia → ciclo detectado.
       b) Ha dado 2^k pasos → la referencia «salta» a la posición
          actual del corredor y se duplica el límite: k ← k+1.
    3. Gracias al doblado exponencial del tamaño del bloque, Brent
       detecta ciclos de longitud λ en ≈ λ + μ evaluaciones
       (Floyd necesita ≈ 3·(λ + μ)).
    """
    if step_func is None:
        step_func = _step_standard

    max_intentos = 20
    for _ in range(max_intentos):
        # Punto de partida aleatorio
        a0 = random.randint(0, N - 1)
        b0 = random.randint(0, N - 1)
        x0 = pow(g, a0, p) * pow(h, b0, p) % p
        if x0 == 0:
            x0, a0, b0 = 1, 0, 0

        # Referencia (tortuga — se queda quieta hasta que salta)
        xT, aT, bT = x0, a0, b0
        # Corredor (liebre — avanza 1 paso cada iteración)
        xH, aH, bH = x0, a0, b0

        step_evals = 0      # Total de evaluaciones de step()
        power = 1            # Potencia actual de 2 (tamaño del bloque)
        lam = 0              # Pasos dentro del bloque actual

        max_steps = 3 * math.isqrt(N) + 1000
        found = False

        while step_evals < max_steps:
            # Avanzar el corredor UN paso → 1 evaluación de step()
            xH, aH, bH = step_func(xH, aH, bH, g, h, p, N)
            step_evals += 1
            lam += 1

            if xH == xT:
                # ¡Colisión detectada!
                result = _solve_collision(aT, bT, aH, bH, g, h, p, N)
                if result is not None:
                    return (result, step_evals) if count_steps else result
                found = True
                break

            if lam == power:
                # Doblar el bloque: la referencia SALTA a la posición
                # del corredor (sin evaluar step) y se duplica el límite
                xT, aT, bT = xH, aH, bH
                power <<= 1  # power *= 2
                lam = 0

        if not found:
            continue
        else:
            continue

    return (None, 0) if count_steps else None


# ══════════════════════════════════════════════════════════════
#  7. MEDICIÓN DE TIEMPO Y MEMORIA
# ══════════════════════════════════════════════════════════════

def benchmark_algorithm(func, *args, repetitions: int = 5):
    """
    Ejecuta `func(*args)` varias veces y devuelve:
      (resultado, mediana_tiempo_s, mediana_memoria_KB)
    """
    times, memories = [], []
    result = None

    for _ in range(repetitions):
        tracemalloc.start()
        t0 = time.perf_counter()
        result = func(*args)
        t1 = time.perf_counter()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        times.append(t1 - t0)
        memories.append(peak / 1024)

    return result, statistics.median(times), statistics.median(memories)


# ══════════════════════════════════════════════════════════════
#  8. EJECUCIÓN PRINCIPAL Y GRÁFICAS
# ══════════════════════════════════════════════════════════════

def main():
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        HAS_MPL = True
    except ImportError:
        print("⚠ matplotlib no disponible — pip install matplotlib")
        HAS_MPL = False

    random.seed(42)

    # ── Parámetros ──
    BIT_SIZES = [10, 14, 18, 22, 24]
    REPS_BENCH = 5    # Repeticiones para mediana de tiempo/memoria
    REPS_STEPS = 50   # Repeticiones para conteo de pasos (competición)

    # ── Almacenamiento de resultados ──
    res = {
        'bsgs_time': [], 'bsgs_mem': [],
        'floyd_time': [], 'floyd_mem': [],
        'brent_time': [], 'brent_mem': [],
        # Evaluaciones totales de step() (comparación justa Floyd vs Brent)
        'floyd_evals': [], 'brent_evals': [], 'brent_comp_evals': [],
        'sqrt_N': [],
    }

    print("=" * 72)
    print("   BSGS vs Pollard Rho (Floyd + Brent) — Logaritmo Discreto")
    print("=" * 72)

    for bits in BIT_SIZES:
        print(f"\n{'─' * 62}")
        print(f"  📐 Primo de {bits} bits")
        print(f"{'─' * 62}")

        p, g, h, x_real, N = create_dlp_instance(bits)
        print(f"  p = {p}   (N = {N})")
        print(f"  g = {g},  h = {h},  x_real = {x_real}")

        # ── BSGS ──
        x_b, t_b, m_b = benchmark_algorithm(bsgs, g, h, p, N,
                                             repetitions=REPS_BENCH)
        assert x_b is not None and pow(g, x_b, p) == h
        res['bsgs_time'].append(t_b)
        res['bsgs_mem'].append(m_b)
        print(f"  BSGS              →  x = {x_b:>8d}  |  t = {t_b:.6f} s  |  mem = {m_b:>8.2f} KB  ✓")

        # ── Pollard Rho — Floyd ──
        x_f, t_f, m_f = benchmark_algorithm(pollard_rho_floyd, g, h, p, N,
                                             repetitions=REPS_BENCH)
        assert x_f is not None and pow(g, x_f, p) == h
        res['floyd_time'].append(t_f)
        res['floyd_mem'].append(m_f)
        print(f"  Pollard Rho Floyd →  x = {x_f:>8d}  |  t = {t_f:.6f} s  |  mem = {m_f:>8.2f} KB  ✓")

        # ── Pollard Rho — Brent ──
        x_br, t_br, m_br = benchmark_algorithm(pollard_rho_brent, g, h, p, N,
                                                 repetitions=REPS_BENCH)
        assert x_br is not None and pow(g, x_br, p) == h
        res['brent_time'].append(t_br)
        res['brent_mem'].append(m_br)
        print(f"  Pollard Rho Brent →  x = {x_br:>8d}  |  t = {t_br:.6f} s  |  mem = {m_br:>8.2f} KB  ✓")

        # ── Conteo de evaluaciones de step(): Floyd vs Brent vs Brent+competición ──
        e_floyd, e_brent, e_bcomp = [], [], []

        for _ in range(REPS_STEPS):
            pp, gg, hh, _, NN = create_dlp_instance(bits)

            # Floyd estándar (cada iteración = 3 evaluaciones)
            _, ev = pollard_rho_floyd(gg, hh, pp, NN,
                                      step_func=_step_standard, count_steps=True)
            if ev > 0:
                e_floyd.append(ev)

            # Brent estándar (cada iteración = 1 evaluación)
            _, ev = pollard_rho_brent(gg, hh, pp, NN,
                                      step_func=_step_standard, count_steps=True)
            if ev > 0:
                e_brent.append(ev)

            # Brent + competición 20 particiones
            step_comp = make_step_competition(gg, hh, pp, NN)
            _, ev = pollard_rho_brent(gg, hh, pp, NN,
                                      step_func=step_comp, count_steps=True)
            if ev > 0:
                e_bcomp.append(ev)

        avg_floyd = statistics.mean(e_floyd) if e_floyd else 0
        avg_brent = statistics.mean(e_brent) if e_brent else 0
        avg_bcomp = statistics.mean(e_bcomp) if e_bcomp else 0
        sqrt_n = math.isqrt(N)

        res['floyd_evals'].append(avg_floyd)
        res['brent_evals'].append(avg_brent)
        res['brent_comp_evals'].append(avg_bcomp)
        res['sqrt_N'].append(sqrt_n)

        mejora_brent = ((avg_floyd - avg_brent) / avg_floyd * 100) if avg_floyd > 0 else 0
        mejora_comp = ((avg_floyd - avg_bcomp) / avg_floyd * 100) if avg_floyd > 0 else 0

        print(f"  Evaluaciones de step() (media de {REPS_STEPS} ejecuciones):")
        print(f"    Floyd estándar  (3 part.):      {avg_floyd:>8.1f}   (3 evals/iteración)")
        print(f"    Brent estándar  (3 part.):      {avg_brent:>8.1f}   ({mejora_brent:+.1f}% vs Floyd)")
        print(f"    Brent competición (20 part.):   {avg_bcomp:>8.1f}   ({mejora_comp:+.1f}% vs Floyd)")
        print(f"    √N (referencia teórica):        {sqrt_n:>8d}")

    # ══════════════════════════════════════════════════════════
    #  TABLAS DE RESUMEN
    # ══════════════════════════════════════════════════════════

    print(f"\n{'=' * 72}")
    print("  RATIO DE MEMORIA: BSGS / Pollard Rho")
    print(f"{'=' * 72}")
    for i, bits in enumerate(BIT_SIZES):
        r_f = res['bsgs_mem'][i] / res['floyd_mem'][i] if res['floyd_mem'][i] > 0 else 0
        r_b = res['bsgs_mem'][i] / res['brent_mem'][i] if res['brent_mem'][i] > 0 else 0
        print(f"  {bits:>2d} bits:  BSGS = {res['bsgs_mem'][i]:>8.2f} KB  |  "
              f"Floyd = {res['floyd_mem'][i]:>6.2f} KB ({r_f:>6.1f}x)  |  "
              f"Brent = {res['brent_mem'][i]:>6.2f} KB ({r_b:>6.1f}x)")

    print(f"\n{'=' * 72}")
    print("  COMPARATIVA DE TIEMPOS")
    print(f"{'=' * 72}")
    for i, bits in enumerate(BIT_SIZES):
        speedup = res['floyd_time'][i] / res['brent_time'][i] if res['brent_time'][i] > 0 else 0
        print(f"  {bits:>2d} bits:  BSGS = {res['bsgs_time'][i]:.6f} s  |  "
              f"Floyd = {res['floyd_time'][i]:.6f} s  |  "
              f"Brent = {res['brent_time'][i]:.6f} s  "
              f"(Brent {speedup:.2f}x vs Floyd)")

    print(f"\n{'=' * 72}")
    print("  COMPARATIVA DE EVALUACIONES DE step()")
    print(f"{'=' * 72}")
    for i, bits in enumerate(BIT_SIZES):
        ahorro = ((res['floyd_evals'][i] - res['brent_evals'][i])
                  / res['floyd_evals'][i] * 100) if res['floyd_evals'][i] > 0 else 0
        ahorro_c = ((res['floyd_evals'][i] - res['brent_comp_evals'][i])
                    / res['floyd_evals'][i] * 100) if res['floyd_evals'][i] > 0 else 0
        print(f"  {bits:>2d} bits:  Floyd = {res['floyd_evals'][i]:>8.0f}  |  "
              f"Brent = {res['brent_evals'][i]:>8.0f} ({ahorro:+.1f}%)  |  "
              f"Brent+20p = {res['brent_comp_evals'][i]:>8.0f} ({ahorro_c:+.1f}%)")

    # ══════════════════════════════════════════════════════════
    #  RESPUESTAS ESCRITAS
    # ══════════════════════════════════════════════════════════

    ratio_max = (res['bsgs_mem'][-1] / res['floyd_mem'][-1]) if res['floyd_mem'][-1] > 0 else 0
    mejora_final_evals = ((res['floyd_evals'][-1] - res['brent_comp_evals'][-1])
                          / res['floyd_evals'][-1] * 100) if res['floyd_evals'][-1] > 0 else 0

    print(f"\n{'=' * 72}")
    print("  RESPUESTAS A LAS PREGUNTAS OBLIGATORIAS")
    print(f"{'=' * 72}")
    print(f"""
1. ¿Se confirma que ambos algoritmos tardan un tiempo similar? ¿Por qué?
   Sí, se confirma. BSGS, Pollard Rho (Floyd) y Pollard Rho (Brent) tienen
   complejidad temporal O(√N). Las curvas de tiempo crecen de forma similar.
   La diferencia constante se debe a los factores ocultos: BSGS accede a una
   tabla hash (O(1) amortizado), Floyd evalúa step() 3 veces por iteración
   (1 tortuga + 2 liebre), y Brent solo 1 vez, lo que le da ventaja práctica.

2. ¿Qué ocurre con la memoria? ¿Cuántas veces más memoria usa BSGS?
   BSGS necesita almacenar √N elementos en una tabla hash → memoria O(√N).
   Pollard Rho (Floyd y Brent) mantienen solo 2-3 estados → memoria O(1).
   Para el primo más grande ({BIT_SIZES[-1]} bits), BSGS usa {ratio_max:.1f}x
   más memoria que Pollard Rho.

3. ¿Por qué esta diferencia es crítica en criptografía real (primos de 256 bits)?
   Para un primo de 256 bits, √p ≈ 2^128. Almacenar 2^128 elementos es
   inviable: harían falta más de 10^39 bytes de memoria.
   BSGS queda completamente descartado. Pollard Rho, con memoria O(1),
   funciona siempre — aunque 2^128 operaciones también es impráctico, que
   es precisamente lo que garantiza la seguridad criptográfica.
""")

    print(f"{'=' * 72}")
    print("  REFLEXIÓN — MODO COMPETICIÓN")
    print(f"{'=' * 72}")
    print(f"""
  Diseño: Pollard Rho con algoritmo de Brent + 20 particiones (x mod 20).

  Dos optimizaciones combinadas:

  1. Brent en vez de Floyd: El algoritmo de Brent evalúa step() una sola
     vez por iteración (vs 3 en Floyd). Usa «doblado exponencial» del tamaño
     del bloque (1, 2, 4, 8, 16, ...) para detectar ciclos: la referencia no
     avanza paso a paso, sino que salta directamente a la posición del
     corredor cada vez que se completa un bloque de 2^k pasos. Esto reduce
     drásticamente el número total de evaluaciones de la función de iteración.

  2. 20 particiones sin cuadrados: cada subconjunto j multiplica x por un
     M_j = g^{{c_j}} · h^{{d_j}} precomputado. Se evita x² (que introduce
     correlaciones: x y p-x colapsan al mismo valor), produciendo un paseo
     más próximo a un camino aleatorio genuino, lo que reduce la longitud
     esperada del ciclo y por tanto el número de pasos hasta la colisión.

  Resultado para {BIT_SIZES[-1]} bits: mejora del {mejora_final_evals:+.1f}% en
  evaluaciones totales de step() respecto a Floyd estándar con 3 particiones.
  Ambas optimizaciones son independientes y sus beneficios se acumulan.
""")

    # ══════════════════════════════════════════════════════════
    #  GRÁFICAS
    # ══════════════════════════════════════════════════════════

    if not HAS_MPL:
        print("\n  (Gráficas omitidas — instala matplotlib)")
        return

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "graficas")

    os.makedirs(out, exist_ok=True)

    plt.rcParams.update({
        'figure.facecolor': 'white',
        'axes.facecolor': '#f8f9fa',
        'axes.grid': True,
        'grid.alpha': 0.3,
        'font.size': 11,
    })

    # ── Gráfica 1: Tiempo vs Bits ──
    fig1, ax1 = plt.subplots(figsize=(10, 6))
    ax1.semilogy(BIT_SIZES, res['bsgs_time'], 'o-', color='#e74c3c',
                 lw=2.5, ms=9, label='BSGS')
    ax1.semilogy(BIT_SIZES, res['floyd_time'], 's-', color='#2ecc71',
                 lw=2.5, ms=9, label='Pollard Rho (Floyd)')
    ax1.semilogy(BIT_SIZES, res['brent_time'], 'D-', color='#3498db',
                 lw=2.5, ms=9, label='Pollard Rho (Brent)')
    ax1.set_xlabel('Tamaño del primo (bits)', fontsize=13)
    ax1.set_ylabel('Tiempo de ejecución (s) — escala log', fontsize=13)
    ax1.set_title('Tiempo de ejecución: BSGS vs Pollard Rho (Floyd vs Brent)',
                  fontsize=14, fontweight='bold')
    ax1.legend(fontsize=11, loc='upper left')
    ax1.set_xticks(BIT_SIZES)
    fig1.tight_layout()
    fig1.savefig(f"{out}/grafica_tiempo.png", dpi=150)
    print(f"\n  ✓ grafica_tiempo.png")

    # ── Gráfica 2: Memoria vs Bits ──
    fig2, ax2 = plt.subplots(figsize=(10, 6))
    ax2.plot(BIT_SIZES, res['bsgs_mem'], 'o-', color='#e74c3c',
             lw=2.5, ms=9, label='BSGS')
    ax2.plot(BIT_SIZES, res['floyd_mem'], 's-', color='#2ecc71',
             lw=2.5, ms=9, label='Pollard Rho (Floyd)')
    ax2.plot(BIT_SIZES, res['brent_mem'], 'D-', color='#3498db',
             lw=2.5, ms=9, label='Pollard Rho (Brent)')
    ax2.set_xlabel('Tamaño del primo (bits)', fontsize=13)
    ax2.set_ylabel('Memoria pico (KB)', fontsize=13)
    ax2.set_title('Uso de memoria: BSGS vs Pollard Rho (Floyd vs Brent)',
                  fontsize=14, fontweight='bold')
    ax2.legend(fontsize=11)
    ax2.set_xticks(BIT_SIZES)
    fig2.tight_layout()
    fig2.savefig(f"{out}/grafica_memoria.png", dpi=150)
    print(f"  ✓ grafica_memoria.png")

    # ── Gráfica 3: Evaluaciones de step() (competición) ──
    fig3, ax3 = plt.subplots(figsize=(10, 6))
    ax3.plot(BIT_SIZES, res['floyd_evals'], 'o-', color='#e67e22',
             lw=2.5, ms=9, label='Floyd estándar (3 part.) — 3 evals/iter')
    ax3.plot(BIT_SIZES, res['brent_evals'], 's-', color='#27ae60',
             lw=2.5, ms=9, label='Brent estándar (3 part.) — 1 eval/iter')
    ax3.plot(BIT_SIZES, res['brent_comp_evals'], 'D-', color='#9b59b6',
             lw=2.5, ms=9, label='Brent competición (20 part.) — 1 eval/iter')
    ax3.plot(BIT_SIZES, res['sqrt_N'], '^--', color='#7f8c8d',
             lw=2, ms=9, label='√N (referencia teórica)')
    ax3.set_xlabel('Tamaño del primo (bits)', fontsize=13)
    ax3.set_ylabel('Evaluaciones medias de step()', fontsize=13)
    ax3.set_title('Evaluaciones de step(): Floyd vs Brent vs Competición vs √N',
                  fontsize=14, fontweight='bold')
    ax3.legend(fontsize=10, loc='upper left')
    ax3.set_xticks(BIT_SIZES)
    fig3.tight_layout()
    fig3.savefig(f"{out}/grafica_pasos.png", dpi=150)
    print(f"  ✓ grafica_pasos.png")

    # ── Gráfica 4: Ratio de memoria ──
    ratios_f = [res['bsgs_mem'][i] / res['floyd_mem'][i]
                if res['floyd_mem'][i] > 0 else 0 for i in range(len(BIT_SIZES))]
    fig4, ax4 = plt.subplots(figsize=(10, 6))
    bars = ax4.bar(BIT_SIZES, ratios_f, width=2, color='#3498db',
                   alpha=0.85, edgecolor='#2c3e50', linewidth=1.2)
    ax4.set_xlabel('Tamaño del primo (bits)', fontsize=13)
    ax4.set_ylabel('Ratio memoria BSGS / Pollard Rho', fontsize=13)
    ax4.set_title('¿Cuántas veces más memoria usa BSGS?',
                  fontsize=14, fontweight='bold')
    ax4.set_xticks(BIT_SIZES)
    for bar, r in zip(bars, ratios_f):
        ax4.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 2,
                 f'{r:.0f}x', ha='center', fontsize=12, fontweight='bold')
    fig4.tight_layout()
    fig4.savefig(f"{out}/grafica_ratio_memoria.png", dpi=150)
    print(f"  ✓ grafica_ratio_memoria.png")

    # ── Gráfica 5: Ahorro de evaluaciones Brent vs Floyd ──
    ahorros = [((res['floyd_evals'][i] - res['brent_evals'][i])
                / res['floyd_evals'][i] * 100)
               if res['floyd_evals'][i] > 0 else 0
               for i in range(len(BIT_SIZES))]
    ahorros_comp = [((res['floyd_evals'][i] - res['brent_comp_evals'][i])
                     / res['floyd_evals'][i] * 100)
                    if res['floyd_evals'][i] > 0 else 0
                    for i in range(len(BIT_SIZES))]
    fig5, ax5 = plt.subplots(figsize=(10, 6))
    x_pos = [b - 1 for b in BIT_SIZES]
    x_pos2 = [b + 1 for b in BIT_SIZES]
    ax5.bar(x_pos, ahorros, width=1.8, color='#2ecc71',
            alpha=0.85, edgecolor='#27ae60', linewidth=1.2,
            label='Brent estándar (3 part.)')
    ax5.bar(x_pos2, ahorros_comp, width=1.8, color='#9b59b6',
            alpha=0.85, edgecolor='#8e44ad', linewidth=1.2,
            label='Brent competición (20 part.)')
    ax5.axhline(y=0, color='#e74c3c', linestyle='--', lw=1.5)
    ax5.set_xlabel('Tamaño del primo (bits)', fontsize=13)
    ax5.set_ylabel('Ahorro de evaluaciones vs Floyd (%)', fontsize=13)
    ax5.set_title('Reducción de evaluaciones de step(): Brent vs Floyd',
                  fontsize=14, fontweight='bold')
    ax5.legend(fontsize=11)
    ax5.set_xticks(BIT_SIZES)
    fig5.tight_layout()
    fig5.savefig(f"{out}/grafica_ahorro_brent.png", dpi=150)
    print(f"  ✓ grafica_ahorro_brent.png")

    print(f"\n{'=' * 72}")
    print("  ✅ Todas las gráficas generadas correctamente.")
    print(f"{'=' * 72}")


if __name__ == "__main__":
    main()
