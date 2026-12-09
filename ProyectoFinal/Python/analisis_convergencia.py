import os                                                                       #Manejo de rutas y creación de carpetas de salida
import numpy as np
import pandas as pd                                                             #Lectura de sujetos_parametros.csv y guardado de tablas
import matplotlib.pyplot as plt
import dinamica
from datos import cargar_sujetos_csv

f_mod = dinamica.modulo_dinamica                                                #Acceso directo a las rutinas y constantes en Fortran

#Paleta de colores
PALETA_12 = [                                                                   #Colores hexadecimales para diferenciar los 12 sujetos
    "#162A54", "#B02A20", "#2E7D32", "#C9972C",                                 #Primeros 4 colores de la paleta base
    "#5E35B1", "#00838F", "#D84315", "#3949AB",                                 #Siguientes 4 colores de contraste
    "#6D4C41", "#2E5A88", "#8E24AA", "#00695C"                                  #Ultimos 4 colores de la paleta de 12 sujetos
]

#Configuración de Matplotlib
plt.rcParams.update({
    "font.size": 10.5,                                                          #Tamaño base de letra
    "axes.labelsize": 11.5,                                                     #Etiquetas de ejes
    "axes.titlesize": 12,                                                       #Titulos de cada subgrafica
    "xtick.labelsize": 9.5,                                                     #Marcas del eje X
    "ytick.labelsize": 9.5,                                                     #Marcas del eje Y
    "legend.fontsize": 7.8,                                                     #Leyenda compacta para los 12 sujetos
    "figure.dpi": 200,                                                          #Resolución de salida
    "axes.grid": True,                                                          #Cuadricula activa
    "grid.alpha": 0.3,                                                          #Transparencia de cuadricula
})


def _correr_integrador_fortran(m, cd0, area, p0, mu, dt, t_eval, metodo):
    """Llama a f_mod.integrar_trayectoria sin fatiga y con w=0."""
    x_meta = 1.0e9                                                              #Meta amplia para integrar hasta t_eval
    max_pasos = max(int(np.ceil(float(t_eval) / float(dt))) + 50, 200000)       #Capacidad de pasos para el arreglo Fortran

    n_pasos, t_arr, x_arr, v_arr, _, _, _, _, ok = f_mod.integrar_trayectoria(  #Ejecuta trayectoria en Fortran
        float(m), float(cd0), float(area), float(p0), float(p0), 0.0,           #Parametros fisicos y sin caida de potencia
        float(mu), 0.0, 0.0, False, float(x_meta), float(t_eval),               #Fricción, viento nulo, sin fatiga, meta y tiempo
        float(dt), int(metodo), int(max_pasos)                                  #Paso temporal, metodo numerico y maximo de pasos
    )

    if not bool(ok) or int(n_pasos) < 1:                                        #Verifica validez de la integración
        raise RuntimeError(f"Fallo en integrar_trayectoria (dt={dt}, metodo={metodo}).")  #Reporta error de ejecución en Fortran

    n = int(n_pasos)                                                            #Numero de instantes guardados
    return float(t_arr[n - 1]), float(x_arr[n - 1]), float(v_arr[n - 1])        #Tiempo, posición y velocidad finales

def _orden_p(e1, e2, dt1, dt2):
    """Calcula el orden de convergencia p = ln(E1/E2) / ln(dt1/dt2)"""
    if e1 <= 1.0e-16 or e2 <= 1.0e-16 or dt1 <= 0.0 or dt2 <= 0.0:              #Evita indeterminaciones
        return np.nan                                                           #Retorna NaN si los errores estan o dt no es valido
    return float(np.log(e1 / e2) / np.log(dt1 / dt2))                           #Estimación numerica del orden p

def ejecutar_fase_12_12sujetos(ruta_sujetos_csv="/content/sujetos_parametros.csv", t_eval=4.0):
    """Ejecuta la Fase 12 completa"""

    sujetos = list(cargar_sujetos_csv(ruta_sujetos_csv).values())  #Utilizar "values" porque se recorren los sujetos como lista de diccionarios
    rho = float(f_mod.rho)                                                      #Densidad del aire [kg/m^3] desde Fortran
    g = float(f_mod.g)                                                          #Gravedad [m/s^2] desde Fortran
    v0_eps = float(f_mod.v0)                                                    #Constante de suavizado [m/s] desde Fortran

#------------------------------------------------------------------------------#
#-------  PARTE (12.1): DEFINIR PASOS TEMPORALES Y EVALUAR CONVERGENCIA --------
#------------------------------------------------------------------------------#
    pasos_dt = [0.1, 0.05, 0.025, 0.0125]                                       #Pasos temporales evaluados [s]
    dt_arr = np.array(pasos_dt, dtype=np.float64)                               #Arreglo de pasos para graficación log-log

    #Diccionarios para almacenar errores en velocidad E_v(dt) por sujeto
    err_c1_euler = {}                                                           #Caso 1 + Euler
    err_c1_rk4 = {}                                                             #Caso 1 + RK4
    err_c2_euler = {}                                                           #Caso 2 + Euler
    err_c2_rk4 = {}                                                             #Caso 2 + RK4

    filas_resumen = []                                                          #Tabla resumen por sujeto y paso dt

    print(f"\n{'Sujeto':<16} | {'C1 Err_v Eul':<13} | {'C1 Err_v RK4':<13} | {'C2 p_Euler':<11} | {'C2 p_RK4':<10}")
    print("-------------------------------------------------------------------------------------------------------------")

    for s in sujetos:                                                           #Recorre los 12 sujetos del CSV
        nombre = s["nombre"]                                                    #Nombre del sujeto actual
        m = s["m"]                                                              #Masa del sujeto [kg]
        mu = s["mu"]                                                            #Coeficiente de fricción del sujeto [-]
        cd0 = s["Cd0"]                                                          #Coeficiente de arrastre base del sujeto [-]
        area = s["A"]                                                           #Area frontal del sujeto [m^2]

        f_const = mu * m * g                                                    #Fuerza constante F = mu * m * g [N]
        #Potencia suficientemente alta para que F_prop = mu*m*g
        p0_c1 = f_const * (500.0 + v0_eps)                                      #Cota alta de potencia para Caso 1

        #Parametros del Caso 2 (arrastre cuadratico con F = mu*m*g, w = 0)
        k_arr = 0.5 * rho * cd0 * area                                          #k = 0.5 * rho * Cd * A [kg/m]
        vt_c2 = np.sqrt(f_const / k_arr)                                        #Velocidad terminal teórica vt = sqrt(F/k) [m/s]
        tau_c2 = m / np.sqrt(f_const * k_arr)                                   #Tiempo caracteristico tau = m/sqrt(F*k) [s]
        p0_c2 = f_const * (vt_c2 + 10.0 + v0_eps)                               #Mantiene F_prop = f_const durante todo el tramo

        ev1_list, rk1_list = [], []                                             #Errores en velocidad para Caso 1
        ev2_list, rk2_list = [], []                                             #Errores en velocidad para Caso 2

#------------------------------------------------------------------------------#
#---------  PARTE (12.2): CALCULAR ERORRES EN POSICION Y VELOCIDAD -------------
#------------------------------------------------------------------------------#
        for dt in pasos_dt:                                                     #Simula con Euler y RK4
            #Caso 1:
            tf1_e, x1_e, v1_e = _correr_integrador_fortran(m, 0.0, area, p0_c1, mu, dt, t_eval, metodo=1)  #Simulación Caso 1 con Euler
            tf1_r, x1_r, v1_r = _correr_integrador_fortran(m, 0.0, area, p0_c1, mu, dt, t_eval, metodo=2)  #Simulación Caso 1 con RK4

            v1_ana_e = (f_const / m) * tf1_e                                    #Solución analitica Caso 1 en tf1_e
            x1_ana_e = 0.5 * (f_const / m) * (tf1_e ** 2)                       #Posición analitica Caso 1 en tf1_e
            v1_ana_r = (f_const / m) * tf1_r                                    # Solución analitica Caso 1 en tf1_r
            x1_ana_r = 0.5 * (f_const / m) * (tf1_r ** 2)                       #Posición analitica Caso 1 en tf1_r

            err_v1_e = abs(v1_e - v1_ana_e)                                     #Error absoluto velocidad Caso 1 Euler
            err_x1_e = abs(x1_e - x1_ana_e)                                     # Error absoluto posición Caso 1 Euler
            err_v1_r = abs(v1_r - v1_ana_r)                                     #Error absoluto velocidad Caso 1 RK4
            err_x1_r = abs(x1_r - x1_ana_r)                                     #Error absoluto posición Caso 1 RK4

            #Caso 2:
            tf2_e, x2_e, v2_e = _correr_integrador_fortran(m, cd0, area, p0_c2, mu, dt, t_eval, metodo=1)  #Simulación Caso 2 con Euler
            tf2_r, x2_r, v2_r = _correr_integrador_fortran(m, cd0, area, p0_c2, mu, dt, t_eval, metodo=2)  #Simulación Caso 2 con RK4

            v2_ana_e = vt_c2 * np.tanh(tf2_e / tau_c2)                          #Solución analitica Caso 2 en tf2_e
            x2_ana_e = vt_c2 * tau_c2 * np.log(np.cosh(tf2_e / tau_c2))         #Posición analitica Caso 2 en tf2_e
            v2_ana_r = vt_c2 * np.tanh(tf2_r / tau_c2)                          #Solución analitica Caso 2 en tf2_r
            x2_ana_r = vt_c2 * tau_c2 * np.log(np.cosh(tf2_r / tau_c2))         #Posición analitica Caso 2 en tf2_r

            err_v2_e = abs(v2_e - v2_ana_e)                                     #Error absoluto velocidad Caso 2 Euler
            err_x2_e = abs(x2_e - x2_ana_e)                                     #Error absoluto posición Caso 2 Euler
            err_v2_r = abs(v2_r - v2_ana_r)                                     #Error absoluto velocidad Caso 2 RK4
            err_x2_r = abs(x2_r - x2_ana_r)                                     #Error absoluto posición Caso 2 RK4

            ev1_list.append(err_v1_e)                                           #Registra error de velocidad Caso 1 Euler para este dt
            rk1_list.append(err_v1_r)                                           #Registra error de velocidad Caso 1 RK4 para este dt
            ev2_list.append(err_v2_e)                                           #Registra error de velocidad Caso 2 Euler para este dt
            rk2_list.append(err_v2_r)                                           #Registra error de velocidad Caso 2 RK4 para este dt

            filas_resumen.append({                                              #Agrega registro detallado del paso dt actual
                "Sujeto": nombre,                                               #Nombre del sujeto
                "dt_s": dt,                                                     #Paso temporal evaluado [s]
                "Caso1_Err_v_Euler": err_v1_e,                                  #Error de velocidad Caso 1 con Euler [m/s]
                "Caso1_Err_x_Euler": err_x1_e,                                  #Error de posición Caso 1 con Euler [m]
                "Caso1_Err_v_RK4": err_v1_r,                                    #Error de velocidad Caso 1 con RK4 [m/s]
                "Caso1_Err_x_RK4": err_x1_r,                                    #Error de posición Caso 1 con RK4 [m]
                "Caso2_Err_v_Euler": err_v2_e,                                  #Error de velocidad Caso 2 con Euler [m/s]
                "Caso2_Err_x_Euler": err_x2_e,                                  #Error de posición Caso 2 con Euler [m]
                "Caso2_Err_v_RK4": err_v2_r,                                    #Error de velocidad Caso 2 con RK4 [m/s]
                "Caso2_Err_x_RK4": err_x2_r,                                    #Error de posición Caso 2 con RK4 [m]
            })

#------------------------------------------------------------------------------#
#-------------  PARTE (12.3): CALCULAR ORDEN DE CONVERGENCIA -------------------
#------------------------------------------------------------------------------#

        err_c1_e_med = float(np.mean(ev1_list))                                 #Promedio de error Caso 1 Euler entre los dt
        err_c1_r_med = float(np.mean(rk1_list))                                 #Promedio de error Caso 1 RK4 entre los dt
        p_eul_2 = np.nanmean([_orden_p(ev2_list[i - 1], ev2_list[i], pasos_dt[i - 1], pasos_dt[i]) for i in range(1, len(pasos_dt))])  #Orden p promedio Caso 2 Euler
        p_rk4_2 = np.nanmean([_orden_p(rk2_list[i - 1], rk2_list[i], pasos_dt[i - 1], pasos_dt[i]) for i in range(1, len(pasos_dt))])  #Orden p promedio Caso 2 RK4
        print(f"{nombre:<16} | {err_c1_e_med:<13.2e} | {err_c1_r_med:<13.2e} | {p_eul_2:<11.2f} | {p_rk4_2:<10.2f}")

        err_c1_euler[nombre] = np.array(ev1_list, dtype=np.float64)             #Guarda vector de errores Caso 1 Euler
        err_c1_rk4[nombre] = np.array(rk1_list, dtype=np.float64)               #Guarda vector de errores Caso 1 RK4
        err_c2_euler[nombre] = np.array(ev2_list, dtype=np.float64)             #Guarda vector de errores Caso 2 Euler
        err_c2_rk4[nombre] = np.array(rk2_list, dtype=np.float64)               #Guarda vector de errores Caso 2 RK4

    df_out = pd.DataFrame(filas_resumen)                                        #Exporta tabla completa de errores
    df_out.to_csv("analisis_convergencia.csv", index=False)                     #Guarda resultados en archivo CSV

#------------------------------------------------------------------------------#
#------------  PARTE (12.4): GENERAR GRAFICA LOG(E) VS LOG(dT) -----------------
#------------------------------------------------------------------------------#
    # Arriba izq: Caso 1 Euler | Arriba der: Caso 1 RK4 #
    # Abajo izq: Caso 2 Euler  | Abajo der: Caso 2 RK4  #

    fig, axes = plt.subplots(2, 2, figsize=(15, 11))                            #Crea cuadricula 2x2 de subgraficas

    config_paneles = [                                                                  #Define configuración de cada uno de los 4 paneles
        (axes[0, 0], err_c1_euler, "Caso 1 (Sin resistencia) — Euler", None, None),     #Panel superior izquierdo
        (axes[0, 1], err_c1_rk4,   "Caso 1 (Sin resistencia) — RK4",   None, None),     #Panel superior derecho
        (axes[1, 0], err_c2_euler, "Caso 2 (Arrastre cuadratico) — Euler", 1.0, ":"),   #Panel inferior izquierdo con guia p=1
        (axes[1, 1], err_c2_rk4,   "Caso 2 (Arrastre cuadratico) — RK4",   4.0, "--"),  #Panel inferior derecho con guia p=4
    ]

    for ax, dic_err, titulo, orden_ref, estilo_ref in config_paneles:           #Itera sobre los 4 paneles log-log
        primer_arr = None                                                       #Referencia inicial para construir recta guia
        for idx_s, (nom_s, arr_e) in enumerate(dic_err.items()):                #Grafica curva de error para cada sujeto

            y_plot = np.maximum(arr_e, 1.0e-18)                                 #Evita ceros en escala logaritmica con seguridad 1e-18
            if primer_arr is None:                                              #Guarda arreglo del primer sujeto como base de guia
                primer_arr = y_plot                                             #Asigna arreglo de referencia
            ax.loglog(                                                          #Dibuja curva log-log de error vs dt
                dt_arr, y_plot, marker="o", markersize=5, linewidth=1.6,        #Pasos dt, errores, marcador y grosor de linea
                color=PALETA_12[idx_s % len(PALETA_12)], label=nom_s            #Color del sujeto y etiqueta en leyenda
            )

        ax.set_xlabel("$\\Delta t$ [s] (escala log)")                           #Etiqueta del eje X
        ax.set_ylabel("Error absoluto $E_v(\\Delta t)$ [m/s] (escala log)")     #Etiqueta del eje Y
        ax.set_title(titulo)                                                    #Titulo del panel actual
        ax.legend(loc="best", ncol=2, frameon=True)                             #Muestra leyenda en dos columnas

    plt.tight_layout()                                                          #Ajusta separación entre los 4 paneles
    ruta_fig = os.path.join("figuras", "convergencia_loglog.png")               #Ruta de salida de la figura de convergencia
    plt.savefig(ruta_fig, dpi=200, bbox_inches="tight")                         #Guarda imagen en alta resolución
    plt.show()                                                                  #Muestra la cuadricula 2x2 en pantalla
    return df_out                                                               #Retorna DataFrame con resultados de convergencia

if __name__ == "__main__":                                                      #Ejecuta la función principal si se corre como script
    ejecutar_fase_12_12sujetos()                                                #Llama a ejecutar_fase_12_12sujetos
