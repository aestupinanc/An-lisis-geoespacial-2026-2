"""Estimación gaussiana por verosimilitud marginal para modelos espaciales.

Las matrices se construyen con las ubicaciones y covariables, sin utilizar las
respuestas retenidas. La escala residual se estima analíticamente en cada
evaluación de la verosimilitud. Los efectos aleatorios se integran exactamente.
"""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_factor, cho_solve, eigh, solve
from scipy.optimize import minimize, minimize_scalar


@dataclass
class Modelo:
    nombre: str
    estructura: str
    X: np.ndarray
    W: np.ndarray | None = None
    Z: np.ndarray | None = None
    A: np.ndarray | None = None
    Z_regiones: np.ndarray | None = None

    def __post_init__(self):
        self.X = np.asarray(self.X, dtype=float)
        self.n = self.X.shape[0]
        self.I = np.eye(self.n)
        if self.estructura in ("jerarquico", "car", "car_jerarquico"):
            self.Z = np.asarray(self.Z, dtype=float)
            if self.Z.shape[0] != self.n:
                raise ValueError("Z y X deben tener el mismo número de filas.")
        if self.estructura in ("car", "car_jerarquico"):
            self.A = np.asarray(self.A, dtype=float)
            if (self.A.shape != (self.Z.shape[1], self.Z.shape[1])
                    or not np.allclose(self.A, self.A.T)
                    or not np.allclose(np.diag(self.A), 0)
                    or np.any(self.A < 0)):
                raise ValueError("A debe ser una adyacencia simétrica, no negativa y sin lazos.")
            laplaciano = np.diag(self.A.sum(axis=1)) - self.A
            valores, vectores = eigh(laplaciano)
            self.autovalores = np.maximum(valores, 0.0)
            self.ZU = self.Z @ vectores
            if self.estructura == "car_jerarquico":
                self.Z_regiones = np.asarray(self.Z_regiones, dtype=float)
                if self.Z_regiones.shape[0] != self.n:
                    raise ValueError("Z_regiones y X deben tener las mismas filas.")
                self.K_regiones = self.Z_regiones @ self.Z_regiones.T
        elif self.estructura == "jerarquico":
            self.K = self.Z @ self.Z.T

    @property
    def nombres_parametros(self):
        return {
            "independiente": (),
            "sar": ("rho",),
            "sem": ("lambda",),
            "jerarquico": ("log_razon_varianzas",),
            "car": ("log_razon_varianzas", "rho_car"),
            "car_jerarquico": ("log_razon_varianzas", "rho_car", "log_razon_regional"),
        }[self.estructura]

    def matrices(self, parametros):
        """Media D beta y covarianza sigma_e² C (C sin escala)."""
        if self.estructura == "independiente":
            return self.X, self.I
        if self.estructura in ("sar", "sem"):
            B = self.I - parametros[0] * self.W
            B_inv = solve(B, self.I, check_finite=False)
            D = B_inv @ self.X if self.estructura == "sar" else self.X
            return D, B_inv @ B_inv.T
        razon = np.exp(parametros[0])
        if self.estructura == "jerarquico":
            return self.X, self.I + razon * self.K
        rho = parametros[1]
        # Q = (1-rho) I + rho (diag(A 1) - A) es definida positiva si rho < 1.
        inv_eig = 1.0 / ((1.0 - rho) + rho * self.autovalores)
        K = (self.ZU * inv_eig) @ self.ZU.T
        C = self.I + razon * K
        if self.estructura == "car_jerarquico":
            C = C + np.exp(parametros[2]) * self.K_regiones
        return self.X, C

    def ajustar(self, y, indices=None, rho_fijo=None):
        """Ajusta ML usando únicamente las respuestas en indices.

        rho_fijo permite perfilar la verosimilitud de un CAR de Leroux.
        """
        if rho_fijo is not None and (self.estructura != "car" or not 0 <= rho_fijo <= 0.995):
            raise ValueError("rho_fijo requiere un CAR simple y un valor entre 0 y 0.995.")
        y = np.asarray(y, dtype=float).reshape(-1)
        obs = np.arange(self.n) if indices is None else np.asarray(indices, dtype=int)
        y_obs = y[obs]
        if not np.isfinite(y_obs).all():
            raise ValueError("Las respuestas observadas deben ser finitas.")

        def perfil(parametros, detalle=False):
            D, C = self.matrices(parametros)
            D_obs = D[obs]
            C_obs = C[np.ix_(obs, obs)]
            factor = cho_factor(C_obs, lower=True, check_finite=False)
            Cinv_D = cho_solve(factor, D_obs, check_finite=False)
            normal = D_obs.T @ Cinv_D
            beta = solve(normal, Cinv_D.T @ y_obs, assume_a="pos", check_finite=False)
            resid = y_obs - D_obs @ beta
            sol = cho_solve(factor, resid, check_finite=False)
            sigma2 = float(resid @ sol / len(obs))
            logdet = 2.0 * np.log(np.diag(factor[0])).sum()
            nll = 0.5 * (len(obs) * (np.log(2.0 * np.pi * sigma2) + 1) + logdet)
            if detalle:
                return nll, beta, sigma2, normal
            return nll

        if self.estructura == "independiente":
            parametros, convergio = np.array([]), True
        elif self.estructura in ("sar", "sem", "jerarquico"):
            limites = (-0.98, 0.98) if self.estructura in ("sar", "sem") else (-16, 8)
            opt = minimize_scalar(lambda p: perfil([p]), bounds=limites,
                                  method="bounded", options={"xatol": 1e-7})
            # Se conserva también la solución anidada de independencia espacial.
            alternativo = 0.0 if self.estructura in ("sar", "sem") else -16.0
            mejor = min((float(opt.x), alternativo), key=lambda p: perfil([p]))
            parametros, convergio = np.array([mejor]), bool(opt.success)
        elif rho_fijo is not None:
            opt = minimize_scalar(lambda r: perfil([r, rho_fijo]), bounds=(-16.0, 8.0),
                                  method="bounded", options={"xatol": 1e-7})
            mejor = min((float(opt.x), -16.0), key=lambda r: perfil([r, rho_fijo]))
            parametros, convergio = np.array([mejor, rho_fijo]), bool(opt.success)
        elif self.estructura == "car":
            limites = [(-16.0, 8.0), (0.0, 0.995)]
            opciones = {"ftol": 1e-10, "gtol": 1e-6, "maxiter": 150}
            candidatos = [
                minimize(perfil, x0, method="L-BFGS-B", bounds=limites,
                         options=opciones)
                for x0 in ((-4, 0.15), (-1, 0.65), (1, 0.90))
            ]
            validos = [opt for opt in candidatos if opt.success and np.isfinite(opt.fun)]
            if not validos:
                raise RuntimeError(f"La optimización de {self.nombre} no convergió.")
            opt = min(validos, key=lambda opt: opt.fun)
            # El modelo con rho=0 es un efecto aleatorio independiente.
            iid = minimize_scalar(lambda r: perfil([r, 0.0]), bounds=(-16.0, 8.0),
                                  method="bounded", options={"xatol": 1e-7})
            opciones_param = (opt.x, np.array([iid.x, 0.0]), np.array([-16.0, 0.0]))
            parametros = min(opciones_param, key=perfil)
            convergio = bool(opt.success)
        else:
            # Se parte del modelo CAR sin el segundo nivel y se evalúa la
            # contribución de los interceptos regionales independientes.
            local = Modelo(self.nombre, "car", self.X, Z=self.Z, A=self.A)
            ajuste_local = local.ajustar(y, obs)
            limites = [(-16.0, 8.0), (0.0, 0.995), (-16.0, 8.0)]
            base = ajuste_local.parametros
            inicios = [np.r_[base, -14.0], np.r_[base, -2.0], (-1, 0.5, -1)]
            candidatos = [
                minimize(perfil, x0, method="L-BFGS-B", bounds=limites,
                         options={"ftol": 1e-10, "gtol": 1e-6, "maxiter": 200})
                for x0 in inicios
            ]
            validos = [opt for opt in candidatos if opt.success and np.isfinite(opt.fun)]
            if not validos:
                raise RuntimeError(f"La optimización de {self.nombre} no convergió.")
            opt = min(validos, key=lambda opt: opt.fun)
            parametros = min((opt.x, np.r_[base, -16.0]), key=perfil)
            convergio = bool(opt.success)

        if not convergio:
            raise RuntimeError(f"La optimización de {self.nombre} no convergió.")
        nll, beta, sigma2, normal = perfil(parametros, detalle=True)
        D, C = self.matrices(parametros)
        cov_beta = sigma2 * solve(normal, np.eye(normal.shape[0]), assume_a="pos")
        # Coeficientes, parámetros libres de covarianza y escala.
        k = len(beta) + len(parametros) + 1 - int(rho_fijo is not None)
        return Ajuste(self, obs, y_obs, parametros, beta, sigma2, cov_beta,
                      -float(nll), k, D, C)


@dataclass
class Ajuste:
    modelo: Modelo
    observados: np.ndarray
    y_obs: np.ndarray
    parametros: np.ndarray
    beta: np.ndarray
    sigma2: float
    cov_beta: np.ndarray
    loglik: float
    k: int
    D: np.ndarray
    C: np.ndarray

    @property
    def aic(self):
        return 2 * self.k - 2 * self.loglik

    @property
    def bic(self):
        return self.k * np.log(len(self.observados)) - 2 * self.loglik

    @property
    def media(self):
        return self.D @ self.beta

    def predecir(self, indices):
        """Predicción condicional de respuestas fuera de la muestra ajustada."""
        idx = np.asarray(indices, dtype=int)
        obs = self.observados
        if np.intersect1d(idx, obs).size:
            raise ValueError("La predicción retenida debe usar índices ajenos al ajuste.")
        factor = cho_factor(self.C[np.ix_(obs, obs)], lower=True)
        innovacion = self.y_obs - self.media[obs]
        return self.media[idx] + self.C[np.ix_(idx, obs)] @ cho_solve(factor, innovacion)

    def efecto_aleatorio(self):
        """E[u | y] con hiperparámetros ML, para los modelos con efectos latentes."""
        if self.modelo.estructura not in ("jerarquico", "car", "car_jerarquico"):
            raise ValueError("Este modelo no tiene un efecto aleatorio aditivo.")
        obs = self.observados
        K = self.C - self.modelo.I
        factor = cho_factor(self.C[np.ix_(obs, obs)], lower=True)
        return K[:, obs] @ cho_solve(factor, self.y_obs - self.media[obs])

    def efecto_regional(self):
        """Media condicional del componente regional del modelo combinado."""
        if self.modelo.estructura != "car_jerarquico":
            raise ValueError("Solo se aplica al CAR con interceptos regionales.")
        obs = self.observados
        K = np.exp(self.parametros[2]) * self.modelo.K_regiones
        factor = cho_factor(self.C[np.ix_(obs, obs)], lower=True)
        return K[:, obs] @ cho_solve(factor, self.y_obs - self.media[obs])

    def residuos_filtrados(self):
        """Residuos blanqueados por la raíz simétrica de C, sin reordenar filas."""
        if len(self.observados) != self.modelo.n:
            raise ValueError("El diagnóstico requiere un ajuste con todos los datos.")
        valores, vectores = eigh(self.C)
        resid = self.y_obs - self.media
        return vectores @ ((vectores.T @ resid) / np.sqrt(valores))
