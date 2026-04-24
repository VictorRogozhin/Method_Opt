import numpy as np


# =========================
# 1. Функция 1 и её градиент
# =========================

def f1(x):
    x1, x2, x3, x4 = x
    quad = (
            5 * x1 ** 2 + 5 * x2 ** 2 + 6 * x3 ** 2 + 6 * x4 ** 2
            + 2 * (x1 * x2 + x1 * x3 + x1 * x4 + x2 * x3 + x2 * x4 + x3 * x4)
    )
    transc = np.exp(x1 - x3) + np.exp(x2 + x4)
    return quad + transc


def grad_f1(x):
    x1, x2, x3, x4 = x
    e13 = np.exp(x1 - x3)
    e24 = np.exp(x2 + x4)

    return np.array([
        10 * x1 + 2 * x2 + 2 * x3 + 2 * x4 + e13,
        2 * x1 + 10 * x2 + 2 * x3 + 2 * x4 + e24,
        2 * x1 + 2 * x2 + 12 * x3 + 2 * x4 - e13,
        2 * x1 + 2 * x2 + 2 * x3 + 12 * x4 + e24,
    ], dtype=float)


# =========================
# 2. Функция 2 и её градиент (Лаб 4)
# =========================

def f2(x):
    x1, x2 = x
    return 2 * x1 + 3 * x2 + np.exp(x1 ** 2 + (1.0 / 3.0) * x2 ** 2)


def grad_f2(x):
    x1, x2 = x
    exp_part = np.exp(x1 ** 2 + (1.0 / 3.0) * x2 ** 2)
    df_dx1 = 2 + 2 * x1 * exp_part
    df_dx2 = 3 + (2.0 / 3.0) * x2 * exp_part
    return np.array([df_dx1, df_dx2], dtype=float)


# ====================================
# 3. Вспомогательные численные функции
# ====================================

def g_vals(x):
    return F @ x - g


def active_set(x, tol=1e-10):
    gv = g_vals(x)
    return [i for i, val in enumerate(gv) if abs(val) <= tol]


def build_active_matrix(active):
    rows = [row.copy() for row in C]
    for idx in active:
        rows.append(F[idx].copy())
    return np.array(rows, dtype=float)


def projected_direction(x, active, grad_f):
    grad = grad_f(x)
    A = build_active_matrix(active)
    n = len(x)
    E = np.eye(n)

    if A.size == 0:
        return -grad

    M = A @ A.T
    M_inv = np.linalg.pinv(M)
    P = E - A.T @ M_inv @ A
    S = -P @ grad
    return S


def lagrange_multipliers_for_active_set(x, active, grad_f):
    grad = grad_f(x)
    A = build_active_matrix(active)
    M = A @ A.T
    w = -np.linalg.pinv(M) @ (A @ grad)
    return w


def backtracking_line_search(x, S, f, grad_f, alpha0=1.0, lam=0.5, eps=1e-6):
    alpha = alpha0
    fx = f(x)
    grad = grad_f(x)

    while alpha > 1e-14:
        x_new = x + alpha * S

        if np.any(F @ x_new - g > 1e-10):
            alpha *= lam
            continue

        if f(x_new) <= fx + eps * alpha * grad.dot(S):
            return alpha

        alpha *= lam

    return 0.0


def is_feasible(x, tol=1e-8):
    eq_ok = np.allclose(C @ x, d, atol=tol)
    ineq_ok = np.all(F @ x - g <= tol)
    return eq_ok and ineq_ok


# ==========================================
# 4. Метод проекции градиента Розена
# ==========================================

def rosen_projected_gradient(x0, f, grad_f, alpha0=1.0, tol_dir=1e-6, tol_mult=1e-6, max_iter=100, verbose=True):
    x = x0.astype(float).copy()

    if not is_feasible(x):
        raise ValueError("Стартовая точка недопустима.")

    for k in range(max_iter):
        active = active_set(x)
        S = projected_direction(x, active, grad_f)
        norm_S = np.linalg.norm(S)

        if verbose:
            print(f"\nИтерация {k}")
            print(f"x = {x}")
            print(f"f(x) = {f(x):.12f}")
            print(f"active = {[i + 1 for i in active]}")
            print(f"||S|| = {norm_S:.6e}")

        if norm_S < tol_dir:
            w = lagrange_multipliers_for_active_set(x, active, grad_f)
            m_eq = C.shape[0]
            u = w[m_eq:] if len(w) > m_eq else np.array([])

            if len(active) == 0:
                if verbose:
                    print("Проекция нулевая, активных неравенств нет. Останов.")
                return x, f(x)

            min_u = np.min(u) if len(u) > 0 else 0.0
            if min_u >= -tol_mult:
                if verbose:
                    print("Все множители при активных неравенствах неотрицательны. Останов.")
                return x, f(x)

            worst_local_idx = int(np.argmin(u))
            worst_constraint = active[worst_local_idx]

            active.remove(worst_constraint)
            S = projected_direction(x, active, grad_f)
            norm_S = np.linalg.norm(S)

            if norm_S < tol_dir:
                return x, f(x)

        alpha = backtracking_line_search(x, S, f, grad_f, alpha0)

        if alpha < 1e-12:
            return x, f(x)

        x_new = x + alpha * S

        correction = C.T @ np.linalg.pinv(C @ C.T) @ (C @ x_new - d)
        x_new = x_new - correction

        if not is_feasible(x_new, tol=1e-6):
            raise RuntimeError("Получена недопустимая точка.")

        if np.linalg.norm(x_new - x) < 1e-12:
            return x_new, f(x_new)

        x = x_new

    return x, f(x)


def show_output(x0, f, grad_f):
    print("Стартовая точка:", x0)
    print("Допустима:", is_feasible(x0))
    print("g(x0) =", g_vals(x0))
    print("f(x0) =", f(x0))

    x_star, f_star = rosen_projected_gradient(x0, f, grad_f, verbose=True)

    print("\n" + "=" * 60)
    print("Найденное решение: x* =", x_star)
    print("f(x*) =", f_star)
    print("=" * 60 + "\n")


# =========================
# 5. Инициализация
# =========================

if __name__ == "__main__":
    print('### Задача 1: функция 4 переменных, H > 0 ###')
    C = np.array([
        [1.0, 1.0, 1.0, 1.0],
        [1.0, 0.0, 1.0, 0.0],
    ])
    d = np.array([0.0, 1.0])

    F = np.array([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, -1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
    g = np.array([2.0, 2.0, 1.0, 1.0])
    x0 = np.array([1.0, -1.0, 0.0, 0.0])

    show_output(x0, f1, grad_f1)

    print('### Задача 2.1: f(x) из Лаб 4, оптимум на границе ###')
    C = np.array([[1.0, 1.0]])
    d = np.array([1.0])

    F = np.array([
        [-1.0, 0.0],
        [0.0, -1.0],
        [1.0, 0.0]
    ])
    g = np.array([0.0, 0.0, 2.0])
    x0 = np.array([0.5, 0.5])

    show_output(x0, f2, grad_f2)

    print('### Задача 2.2: f(x) из Лаб 4, оптимум строго внутри области неравенств ###')
    C = np.array([[1.0, -1.0]])
    d = np.array([1.0])

    F = np.array([
        [-1.0, 0.0],
        [0.0, -1.0],
        [1.0, 0.0]
    ])
    g = np.array([10.0, 10.0, 10.0])
    x0 = np.array([0.0, -1.0])

    show_output(x0, f2, grad_f2)