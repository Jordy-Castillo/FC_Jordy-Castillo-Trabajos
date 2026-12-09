import os                                                                       #Manejo de rutas y carpetas de salida
import numpy as np
import pandas as pd                                                             #Lectura del CSV de sujetos y exportación de tablas
import matplotlib.pyplot as plt
import dinamica
from datos import cargar_sujetos_csv

f_mod = dinamica.modulo_dinamica                                                #Acceso directo al módulo Fortran "modulo_dinamica"

#Paleta de colores
COLOR_SIN_FATIGA = "#162A54"                                                    #Azul oscuro: referencia / tracción real / canónica
COLOR_CON_FATIGA = "#B02A20"                                                    #Rojo: umbral critico / Mach 1 / fricción critica
COLOR_RESERVA = "#2E7D32"                                                       #Verde: velocidad maxima por tracción
COLOR_CRITICA = "#C9972C"                                                       #Dorado: lineas de referencia

#Configuración visual de Matplotlib
plt.rcParams.update({
    "font.size": 11,                                                            #Tamaño de fuente general
    "axes.labelsize": 12,                                                       #Tamaño de etiquetas de ejes
    "axes.titlesize": 13,                                                       #Tamaño de titulos de graficas
    "xtick.labelsize": 10,                                                      #Tamaño de marcas en eje X
    "ytick.labelsize": 10,                                                      #Tamaño de marcas en eje Y
    "legend.fontsize": 9.5,                                                     #Tamaño de texto en leyendas
    "figure.dpi": 200,                                                          #Resolución de salida
    "axes.grid": True,                                                          #Cuadricula activada
    "grid.alpha": 0.3,                                                          #Transparencia suave de cuadricula
})

def _biseccion_py(func, a, b, tol=1.0e-7, max_iter=100):                        #Resuelve func(x) = 0 en [a, b] evitando callback de f2py
    x_izq = float(a)                                                            #Extremo inferior inicial del intervalo
    x_der = float(b)                                                            #Extremo superior inicial del intervalo
    f_izq = float(func(x_izq))                                                  #Evalua función en extremo inferior
    f_der = float(func(x_der))                                                  #Evalua función en extremo superior

    if abs(f_izq) == 0.0:                                                       #Comprueba raiz exacta en limite izquierdo
        return x_izq, 0, 0.0, True                                              #Retorna raiz inmediata

    if abs(f_der) == 0.0:                                                       #Comprueba raiz exacta en limite derecho
        return x_der, 0, 0.0, True                                              #Retorna raiz inmediata

    if f_izq * f_der > 0.0:                                                     #Verifica cambio de signo en el intervalo
        return 0.5 * (x_izq + x_der), 0, abs(x_der - x_izq), False              #Sin cambio de signo: retorna punto medio sin convergencia

    x_mid = 0.5 * (x_izq + x_der)                                               #Inicializa punto medio
    for it in range(1, int(max_iter) + 1):                                      #Itera hasta tolerancia o limite de iteraciones
        x_mid = 0.5 * (x_izq + x_der)                                           #Calcula nuevo punto medio del intervalo
        f_mid = float(func(x_mid))                                              #Evalua residuo en el punto medio
        err = 0.5 * abs(x_der - x_izq)                                          #Estima cota de error absoluto

        if abs(f_mid) == 0.0 or err <= float(tol):                              #Verifica criterio de convergencia
            return x_mid, it, err, True                                         #Retorna raiz encontrada y metricas

        if f_izq * f_mid < 0.0:                                                 #La raiz esta en el subintervalo izquierdo
            x_der = x_mid                                                       #Actualiza extremo derecho
            f_der = f_mid                                                       #Actualiza valor en extremo derecho
        else:                                                                   #La raiz esta en el subintervalo derecho
            x_izq = x_mid                                                       #Actualiza extremo izquierdo
            f_izq = f_mid                                                       #Actualiza valor en extremo izquierdo

    return x_mid, int(max_iter), 0.5 * abs(x_der - x_izq), False                #Retorna mejor aproximación tras max_iter

def _velocidad_terminal_potencia(p_watts, m, mu, cd0, area):
    """Calcula la velocidad terminal para una potencia candidata. Cd0 es el coeficiente base: Fortran aplica factor_mach"""

    p_val = float(p_watts)                                                      #Convierte la potencia candidata a flotante [W]

    if p_val <= 0.0:                                                            #Verifica si la potencia es nula o negativa
        return 0.0                                                              #Sin potencia positiva no existe velocidad terminal

    #Fuerza maxima disponible por tracción
    f_trac = float(f_mod.fuerza_propulsion(0.0, p_val, float(m), float(mu)))    #Calcula el limite de agarre en el suelo (mu * m * g) [N]
    
    #Resistencia longitudinal en Mach 1. Se pasa Cd0, no Cd1, para evitar aplicar dos veces factor_mach
    f_res_mach1, _ = f_mod.fuerza_resistencia(float(f_mod.cs), 0.0, 0.0,float(cd0), float(area))  #Evalua el arrastre del aire exactamente a 343 m/s [N]

    #Si la tracción limita antes de llegar a Mach 1, buscamos el equilibrio dentro del intervalo [0, cs]
    if f_trac < f_res_mach1 and f_trac > 0.0:                                   #Comprueba si el sujeto patina antes de alcanzar Mach 1

        def residuo_v(v_cand):                                                  #Define función de equilibrio de fuerzas F_prop - F_res = 0
            fp = float(f_mod.fuerza_propulsion(float(v_cand), p_val, float(m), float(mu)))  #Fuerza propulsora a la velocidad candidata [N]

            fr, _ = f_mod.fuerza_resistencia(float(v_cand), 0.0, 0.0, float(cd0), float(area))  #Fuerza de arrastre aerodinamico a v_cand [N]
            return fp - fr                                                      #Diferencia neta de fuerzas [N]

        v_raiz, _, _, conv_v = _biseccion_py(residuo_v, 0.0, float(f_mod.cs), 1.0e-7, 100 )  #Resuelve por bisección en el rango subsónico [0, cs]

        return float(v_raiz) if conv_v else 0.0                                 #Retorna la velocidad terminal hallada si convergió

    #Si la tracción permite llegar a Mach 1, ampliamos la cota superior hasta encontrar el cambio de signo
    v_hi = float(f_mod.cs)

    while True:                                                                 #Bucle para expandir el limite superior de velocidad
        fr_hi, _ = f_mod.fuerza_resistencia(v_hi, 0.0, 0.0, float(cd0), float(area))  #Calcula el arrastre aerodinamico en la cota v_hi [N]

        fp_hi = p_val / (v_hi + float(f_mod.v0))                                #Calcula el empuje propulsor por potencia en v_hi [N]

        if fp_hi <= fr_hi or v_hi > 1.0e5:                                      #Detiene la expansión cuando el arrastre supera al empuje
            break                                                               #Sale del bucle al asegurar el cambio de signo

        v_hi *= 2.0                                                             #Duplica la cota superior de velocidad para seguir buscando

    def residuo_pot(v_cand):                                                    #Define función residual para regimen de alta potencia
        fp = min( f_trac, p_val / (float(v_cand) + float(f_mod.v0)))            #Fuerza propulsora acotada por tracción maxima y potencia [N]
        fr, _ = f_mod.fuerza_resistencia( float(v_cand), 0.0, 0.0, float(cd0), float(area))  #Fuerza de resistencia aerodinamica en v_cand [N]
        return fp - fr                                                          #Residuo neto F_prop - F_res_x [N]

    v_raiz, _, _, conv_v = _biseccion_py(residuo_pot, 0.0, v_hi, 1.0e-7, 120)   #Halla la raiz de equilibrio en el intervalo [0, v_hi]

    return float(v_raiz) if conv_v else 0.0                                     #Devuelve la velocidad terminal o 0.0 si no convergió

def _potencia_critica_biseccion(m, mu, cd0, cd1, area, v_objetivo=343.0):
    """Busca la potencia para la que la velocidad terminal alcanza la velocidad objetivo.
                              cd0: coeficiente de arrastre base.
             cd1: coeficiente efectivo en Mach 1, solo para la referencia analitica"""

    #Estimación analitica de referencia
    p_crit_teo = (0.5 * float(cd1) * float(f_mod.rho)* float(area) * (float(v_objetivo) ** 3))  #Potencia teórica clasica

    p_min = 0.0                                                                 #Limite inferior inicial de potencia de busqueda [W]
    p_max = max(2.5 * p_crit_teo, 1.0e6)                                        #Limite superior inicial holgado (al menos 1 MW) [W]

    def G_potencia(p_cand):                                                     #Define función objetivo G(P) = v_term(P) - v_objetivo = 0
        v_term = _velocidad_terminal_potencia(p_cand, m, mu, cd0, area)         #Calcula velocidad terminal para la potencia candidata [m/s]
        return v_term - float(v_objetivo)                                       #Retorna diferencia respecto a la velocidad objetivo [m/s]

    #Comprobar que el intervalo realmente encierra una raiz
    g_min = G_potencia(p_min)                                                   #Evalua G(P) en el extremo inferior (normalmente negativo)
    g_max = G_potencia(p_max)                                                   #Evalua G(P) en el extremo superior (debe ser positivo)

    #Ampliar la potencia maxima si todavia no hay cambio de signo
    intentos = 0

    while g_min * g_max > 0.0 and intentos < 10:                                #Mientras ambos extremos tengan el mismo signo
        p_max *= 2.0                                                            #Duplica la cota maxima de potencia candidata [W]
        g_max = G_potencia(p_max)                                               #Reevalua la función objetivo en el nuevo limite superior
        intentos += 1                                                           #Incrementa el contador de intentos de expansión

    if g_min * g_max > 0.0:                                                     #Si tras 10 intentos sigue sin haber cambio de signo
        return 0.0, 0, np.inf, False                                            #Retorna fallo de convergencia (ej. limitado por tracción)

    #Ejecutar bisección
    p_bis, iter_bis, err_bis, conv_bis = _biseccion_py(G_potencia, p_min, p_max, 1.0, 150)   #Busca la potencia critica con tolerancia de 1.0 W
    return (float(p_bis), int(iter_bis), float(err_bis), bool(conv_bis))        #Retorna potencia hallada, iteraciones, error y estado

def ejecutar_fase_11(ruta_sujetos_csv="/content/sujetos_parametros.csv"):
    """Ejecuta la Fase 11 (Simulación 4) usando f_mod y los datos del CSV"""
    sujetos = cargar_sujetos_csv(ruta_sujetos_csv)                              #Carga los 12 sujetos desde el CSV

#------------------------------------------------------------------------------#
#----  PARTE (11.1): DEFINIR VELOCIDAD OBJETIVO Y CALCULAR POTENCIA CRITICA ----
#------------------------------------------------------------------------------#
    vs = float(f_mod.cs)                                                        #Velocidad del sonido objetivo vs = 343.0 m/s
    rho = float(f_mod.rho)                                                      #Densidad del aire [kg/m^3]
    g = float(f_mod.g)                                                          #Gravedad [m/s^2]
    factor_mach_1 = float(f_mod.factor_mach(vs / cs if (cs := float(f_mod.cs)) > 0 else 1.0))  #Multiplicador en Mach 1 desde Fortran

    registros = []                                                              #Lista de resultados de los 12 sujetos

    print(f"\n{'Sujeto':<16} | {'P_crit [MW]':<11} | {'P_bis [MW]':<10} | {'mu_crit':<9} | {'v_trac [m/s]':<12} | {'v_canon [m/s]':<13}")
    print("----------------------------------------------------------------------------------------------------")

    for nombre, p in sujetos.items():                                           #Recorre los 12 sujetos
        m = p["m"]                                                              #Masa [kg]
        area = p["A"]                                                           #Area transversal [m^2]
        cd0 = p["Cd0"]                                                          #Coeficiente de arrastre base [-]
        mu = p["mu"]                                                            #Coeficiente de fricción [-]
        v_canon = p["v_canon"]                                                  #Velocidad canónica [m/s]

        cd1 = cd0 * factor_mach_1                                               #Coeficiente de arrastre en Mach 1 [-]
        p_crit_w = 0.5 * cd1 * rho * area * (vs ** 3)                           #Potencia critica analitica [W]
        p_crit_mw = p_crit_w / 1.0e6                                            #Potencia critica en megawatts [MW]

#------------------------------------------------------------------------------#
#-- PARTE (11.2): CALCULAR COEFICIENTE DE FRICCIÓN CRITICO Y VELOCIDAD MAXIMA --
#------------------------------------------------------------------------------#
        mu_crit = (cd1 * rho * area * (vs ** 2)) / (2.0 * m * g)                #Fricción minima para sostener Mach 1 sin patinar [-]
        v_max_trac = np.sqrt((2.0 * mu * m * g) / (rho * cd1 * area))           #Limite de velocidad por tracción terrestre [m/s]

#------------------------------------------------------------------------------#
#----------  PARTE (11.3): COMPARACION CON LAS VELOCIDADES CANONICAS -----------
#------------------------------------------------------------------------------#
        supera_mach1_canon = (v_canon >= vs)                                    #Su velocidad canónica alcanza o supera 343 m/s?
        supera_mach1_trac = (v_max_trac >= vs)                                  #Puede alcanzar 343 m/s solo por tracción?
        requiere_propulsion_extra = bool(supera_mach1_canon and (not supera_mach1_trac))  #Requiere empuje no limitado por tracción

#------------------------------------------------------------------------------#
#----------  PARTE (11.4): IMPLEMENTAR BISECCIÓN PARA POTENCIA CRITICA ---------
#------------------------------------------------------------------------------#
        p_bis_w, n_iter, err_bis, conv_bis = _potencia_critica_biseccion( m, mu_crit, cd0, cd1, area, v_objetivo=vs )  #Calcula potencia critica por bisección
        p_bis_mw = p_bis_w / 1.0e6                                              #Potencia critica hallada por bisección [MW]
        error_rel_bis = abs(p_bis_w - p_crit_w) / p_crit_w if p_crit_w > 0 else 0.0  #Error relativo frente al valor analitico

        registros.append({                                                      #Guarda fila en tabla de resultados
            "Sujeto": nombre,                                                   #Nombre del sujeto
            "Categoria": p["categoria"],                                        #Categoria ("Real" o "Ficticio")
            "Masa_kg": m,                                                       #Masa [kg]
            "Area_m2": area,                                                    #Area transversal [m^2]
            "Cd0": cd0,                                                         #Coeficiente de arrastre base [-]
            "Cd1_Mach1": cd1,                                                   #Coeficiente de arrastre en Mach 1 [-]
            "P_crit_MW": p_crit_mw,                                             #Potencia critica analitica [MW]
            "P_crit_Biseccion_MW": p_bis_mw,                                    #Potencia critica numerica por bisección [MW]
            "Error_Rel_Biseccion": error_rel_bis,                               #Error relativo frente al calculo analitico [-]
            "Iter_Biseccion": n_iter,                                           #Iteraciones de bisección usadas
            "Conv_Biseccion": conv_bis,                                         #Indicador de convergencia de bisección
            "mu_crit": mu_crit,                                                 #Coeficiente de fricción critico [-]
            "mu_CSV": mu,                                                       #Coeficiente de fricción del CSV [-]
            "v_max_traccion_ms": v_max_trac,                                    #Velocidad maxima limitada por tracción [m/s]
            "v_canon_ms": v_canon,                                              #Velocidad canónica [m/s]
            "Supera_Mach1_Canon": supera_mach1_canon,                           #Booleano: velocidad canónica >= Mach 1
            "Supera_Mach1_Traccion": supera_mach1_trac,                         #Booleano: velocidad por tracción >= Mach 1
            "Requiere_Propulsion_Extra": requiere_propulsion_extra,             #Booleano: requiere propulsión adicional
        })

        print(f"{nombre:<16} | {p_crit_mw:<11.2f} | {p_bis_mw:<10.2f} | {mu_crit:<9.2f} | {v_max_trac:<12.2f} | {v_canon:<13.2f}")

    df_mach1 = pd.DataFrame(registros)                                          #Construye DataFrame de la Simulación 4
    ruta_csv_out = "simulacion04_mach1_resultados.csv"                          #Nombre de archivo de salida
    df_mach1.to_csv(ruta_csv_out, index=False)                                  #Exporta tabla a CSV

#------------------------------------------------------------------------------#
#-------------------------------  GRAFICAS -------------------------------------
#------------------------------------------------------------------------------#
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))                            #Lienzo 2x2
    ax_p, ax_mu = axes[0, 0], axes[0, 1]                                        #Fila superior: P_critica y mu_crit
    ax_fict, ax_bis = axes[1, 0], axes[1, 1]                                    #Fila inferior: comparación ficticios y bisección

    nombres = df_mach1["Sujeto"].values                                         #Etiquetas de los 12 sujetos
    idx = np.arange(len(nombres))                                               #Posiciones en eje X

    #Potencia critica analitica [MW] en escala logaritmica
    ax_p.bar(idx, df_mach1["P_crit_MW"], color=COLOR_SIN_FATIGA, alpha=0.9)     #Dibuja barras de potencia critica en MW
    ax_p.set_yscale("log")                                                      #Escala logaritmica por variación entre sujetos
    ax_p.set_xticks(idx)                                                        #Posiciona marcas en el eje X
    ax_p.set_xticklabels(nombres, rotation=35, ha="right")                      #Etiqueta cada barra con el nombre del sujeto
    ax_p.set_ylabel("Potencia critica $P_{\\mathrm{critica}}$ [MW]")            #Etiqueta eje Y
    ax_p.set_title("11.a.a Potencia Critica para Sostener $v_s = 343\\ \\mathrm{m/s}$")  #Titulo de subgrafica 11.1

    #Coeficiente de fricción critico mu_crit vs mu del CSV
    ancho = 0.38                                                                #Ancho de cada barra agrupada
    ax_mu.bar(idx - ancho / 2, df_mach1["mu_CSV"], ancho, label="$\\mu$ (CSV)", color=COLOR_SIN_FATIGA)  #Barras de fricción del CSV
    ax_mu.bar(idx + ancho / 2, df_mach1["mu_crit"], ancho, label="$\\mu_{\\mathrm{crit}}$ (Mach 1)", color=COLOR_CON_FATIGA)
    ax_mu.set_yscale("log")                                                     #Escala logaritmica para comparar órdenes de magnitud
    ax_mu.set_xticks(idx)                                                       #Posiciona marcas en el eje X
    ax_mu.set_xticklabels(nombres, rotation=35, ha="right")                     #Etiqueta cada sujeto en el eje X
    ax_mu.set_ylabel("Coeficiente de fricción [-]")                             #Etiqueta eje Y
    ax_mu.set_title("11.b. Fricción Critica $\\mu_{\\mathrm{crit}}$ vs. $\\mu$ del CSV")
    ax_mu.legend(loc="upper left")                                              #Muestra leyenda en esquina superior izquierda

    #Comparacion en personajes ficticios
    df_fict = df_mach1[df_mach1["Categoria"] == "Ficticio"]                     #Filtra filas de personajes ficticios
    idx_f = np.arange(len(df_fict))                                             #Indices para el eje X de ficticios
    ax_fict.bar(idx_f - ancho / 2, df_fict["v_canon_ms"], ancho, label="$v_{\\mathrm{canónica}}$ [m/s]", color=COLOR_SIN_FATIGA)
    ax_fict.bar(idx_f + ancho / 2, df_fict["v_max_traccion_ms"], ancho, label="$v_{\\max,\\mathrm{tracción}}$ [m/s]", color=COLOR_RESERVA)
    ax_fict.axhline(vs, color=COLOR_CON_FATIGA, linestyle="--", linewidth=1.6, label="Mach 1 ($343\\ \\mathrm{m/s}$)")  #Linea de referencia en Mach 1 (343 m/s)
    ax_fict.set_yscale("log")                                                   #Escala logaritmica por rangos amplios en ficticios
    ax_fict.set_xticks(idx_f)                                                   #Posiciona marcas en el eje X
    ax_fict.set_xticklabels(df_fict["Sujeto"].values, rotation=30, ha="right")  #Etiqueta cada personaje ficticio
    ax_fict.set_ylabel("Velocidad [m/s] (escala log)")                          #Etiqueta eje Y
    ax_fict.set_title("11.c. Ficticios: $v_{\\mathrm{canónica}}$, $v_{\\max,\\mathrm{tracción}}$ y Mach 1")  #Titulo de subgrafica 11.3
    ax_fict.legend(loc="upper right", fontsize=8.5)                             #Muestra leyenda en esquina superior derecha

    #Comparacion directa P_critica vs Biseccion numerica
    ax_bis.scatter(df_mach1["P_crit_MW"], df_mach1["P_crit_Biseccion_MW"], color=COLOR_CON_FATIGA, zorder=3, label="Bisección vs. Analitica")  #Puntos comparativos analitico vs bisección
    min_p = min(df_mach1["P_crit_MW"].min(), df_mach1["P_crit_Biseccion_MW"].min()) * 0.8
    max_p = max(df_mach1["P_crit_MW"].max(), df_mach1["P_crit_Biseccion_MW"].max()) * 1.15
    ax_bis.plot([min_p, max_p], [min_p, max_p], linestyle="--", color=COLOR_CRITICA, label="Identidad ($P_{\\mathrm{bis}} = P_{\\mathrm{crit}}$)")  #Recta de identidad de referencia
    ax_bis.set_xscale("log")                                                    #Escala logaritmica en eje X
    ax_bis.set_yscale("log")                                                    #Escala logaritmica en eje Y
    ax_bis.set_xlabel("Potencia critica analitica $P_{\\mathrm{critica}}$ [MW]")  #Etiqueta eje X
    ax_bis.set_ylabel("Potencia critica por bisección $P_{\\mathrm{bis}}$ [MW]")  #Etiqueta eje Y
    ax_bis.set_title("11.d. Verificación por Bisección de $G(P) = v_{\\mathrm{term}}(P) - 343 = 0$")
    ax_bis.legend(loc="upper left")                                             #Muestra leyenda en esquina superior izquierda

    plt.tight_layout()                                                          #Ajusta separación entre subgraficas
    ruta_fig = os.path.join("figuras", "simulacion4_mach1.png")                 #Ruta de la figura generada
    plt.savefig(ruta_fig, dpi=200, bbox_inches="tight")
    plt.show()

    return df_mach1                                                             #Devuelve DataFrame final


if __name__ == "__main__":                                                      #Ejecuta la Fase 11 al correr el script
    ejecutar_fase_11()                                                          #Llama a la función principal de la Fase 11
