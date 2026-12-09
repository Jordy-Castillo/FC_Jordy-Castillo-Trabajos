import numpy as np
import dinamica
from datos import cargar_sujetos_csv
from simulacion_base import simular_rk4_completa

f_mod = dinamica.modulo_dinamica                                                #Acceso directo al módulo Fortran compilado con F2PY

#Reutilizamos el integrador comun de simulacion_base.py
_simular_rk4 = simular_rk4_completa

def _biseccion(funcion, a, b, tol=1e-3, max_iter=60):
    """Busca una raiz de funcion(x) = 0 en [a, b] mediante bisección"""
    fa = float(funcion(a))                                                      #Evalua la función objetivo en el extremo izquierdo a
    fb = float(funcion(b))                                                      #Evalua la función objetivo en el extremo derecho b

    if fa * fb > 0.0:                                                           #Comprueba si ambos extremos tienen el mismo signo
        raise ValueError(                                                       #Lanza error si el teorema del valor intermedio no garantiza raiz en [a, b]
            f"No hay cambio de signo en [{a}, {b}]: f({a})={fa:.4f}, f({b})={fb:.4f}"
        )

    izq = float(a)                                                              #Inicializa el limite izquierdo del intervalo actual
    der = float(b)                                                              #Inicializa el limite derecho del intervalo actual
    f_izq = fa                                                                  #Guarda el valor de la función en izq
    punto_medio = 0.5 * (izq + der)                                             #Calcula el punto medio inicial del intervalo
    f_medio = fb                                                                #Inicializa el valor de la función en el punto medio

    for iteracion in range(1, max_iter + 1):                                    #Iterar hasta alcanzar max_iter o la tolerancia requerida
        punto_medio = 0.5 * (izq + der)                                         #Calcular el nuevo punto medio entre izq y der
        f_medio = float(funcion(punto_medio))                                   #Evaluar el residuo en el punto medio actual
        error_intervalo = 0.5 * (der - izq)                                     #Estimar el error maximo en x como la semiamplitud del intervalo

        if abs(f_medio) <= tol or error_intervalo <= tol:                       #Verifica si el residuo/ancho estan dentro de tol
            return punto_medio, abs(f_medio), iteracion                         #Devuelve la raiz aproximada, el error absoluto y las iteraciones usadas

        if f_izq * f_medio < 0.0:                                               #Comprueba si hay cambio de signo
            der = punto_medio                                                   #Reduce el intervalo moviendo el limite derecho al punto medio
        else:                                                                   #Si no hay cambio de signo en la mitad izq, la raiz esta der
            izq = punto_medio                                                   #Mueve el limite izquierdo al punto medio
            f_izq = f_medio                                                     #Actualiza f_izq con el valor evaluado en el nuevo lim izquierdo

    return punto_medio, abs(f_medio), max_iter                                  #Si se agotan las iteraciones, devuelve la mejor aproximación

#### PARTE (7.1): CALIBRACIÓN DE POTENCIA INICIAL ####

def calibrar_potencia_inicial(sujeto, objetivo, modo="tiempo_100m", p_min=400.0, p_max=30000.0):
    """Calibra P0 por bisección para tiempo_100m, velocidad_3s o velocidad_max"""
    w0 = float(sujeto.get("W0_prime", 0.0))                                     #Obtiene reserva anaeróbica inicial W'_0 [J] (0.0 por defecto)
    f_inf_base = float(sujeto.get("f_inf", 0.5))                                #Obtiene relación Pcp/P0 base (0.5 por defecto)

    def residuo(p0_candidata):                                                  #Define la función cuyo cero se buscara variando P0
        p = dict(sujeto)                                                        #Crea una copia del diccionario del sujeto (ahorrar codigo)
        p["P0"] = float(p0_candidata)                                           #Asigna la potencia pico candidata P0 [W]

        if modo == "velocidad_max":                                             #Rama de calibración basada en velocidad maxima alcanzada
            sim = _simular_rk4(p, x_meta=2000.0, t_max=60.0, dt=0.01)           #Simula hasta 2000 m o 60 s con paso de 0.01 s
            if sim["ok"] and sim["n"] > 0:                                      #Comprueba que la simulación haya sido valida y tenga datos
                return float(np.max(sim["v"])) - float(objetivo)                #Devuelve diferencia entre velocidad maxima simulada y objetivo
            return -float(objetivo)                                             #Devuelve valor negativo de respaldo si la simulación falla

        pcp_usada = f_inf_base * float(p0_candidata)                            #Calcula potencia critica proporcional a la P0 candidata
        p["Pcp"] = pcp_usada                                                    #Guarda la potencia critica candidata en el diccionario p

        if w0 > 0.0 and p["P0"] > p["Pcp"]:                                     #Verifica condiciones fisicas para calcular tauP desde W'_0
            p["tauP"] = w0 / (p["P0"] - p["Pcp"])                               #Calcula tauP = W'_0 / (P0 - Pcp) [s]
        else:                                                                   #Si no aplica la fórmula anterior
            p["tauP"] = float(sujeto.get("tauP", 10.0))                         #Usa tauP del sujeto o 10.0 s por defecto

        if modo == "tiempo_100m":                                               #Rama de calibración basada en tiempo de llegada a 100 m
            sim = _simular_rk4(p, x_meta=100.0, t_max=60.0, dt=0.01)            #Simula carrera de 100 m con limite de 60 s y dt = 0.01 s
            if sim["ok"] and sim["meta"]:                                       #Verifica que la simulación sea valida y cruce los 100 m
                return sim["t_meta"] - float(objetivo)                          #Devuelve diferencia entre tiempo de llegada simulado y objetivo [s]
            return 60.0 - float(objetivo)                                       #Devuelve residuo usando t_max si no alcanzó la meta

        if modo == "velocidad_3s":                                              #Rama de calibración basada en velocidad a los 3.0 segundos
            sim = _simular_rk4(p, x_meta=1000.0, t_max=3.0, dt=0.005)           #Simula hasta t_max = 3.0 s con paso fino dt = 0.005 s
            if sim["ok"] and sim["n"] > 0:                                      #Comprueba que haya pasos validos registrados
                return float(sim["v"][-1]) - float(objetivo)                    #Devuelve velocidad final a los 3 s menos velocidad objetivo [m/s]
            return -float(objetivo)                                             #Devuelve valor de respaldo si la simulación no es valida

        raise ValueError(f"Modo de calibración no reconocido: '{modo}'")        #Lanza error si se pasa un modo no soportado

    intentos = 0                                                                #Contador de expansiones de intervalo antes de biseccionar
    while intentos < 5:                                                         #Permite hasta 5 expansiones del intervalo [p_min, p_max]
        fa = float(residuo(p_min))                                              #Evalua residuo en el limite inferior actual
        fb = float(residuo(p_max))                                              #Evalua residuo en el limite superior actual
        if fa * fb <= 0.0:                                                      #Si hay cambio de signo (o cero exacto), el intervalo es valido
            break                                                               #Sale del bucle de expansión

        if fb < 0.0:                                                            #Si en p_max aun no se alcanza el objetivo (residuo negativo)
            p_max *= 10.0                                                       #Amplia el limite superior multiplicandolo por 10
        else:                                                                   #Si el residuo en p_max ya es positivo o cero, baja el limite inferior
            p_min /= 10.0                                                       #Reduce el limite inferior dividiendolo entre 10
        intentos += 1                                                           #Incrementa el contador de intentos de expansión

    p0_cal, err, iters = _biseccion(residuo, p_min, p_max)                      #Ejecuta bisección en [p_min, p_max] para hallar P0 calibrada
    return {"P0": float(p0_cal), "err": float(err), "iters": int(iters)}        #Retorna diccionario con P0 calibrada, error e iteraciones


#### PARTE (7.2): CALIBRACIÓN DE POTENCIA CRITICA Y CONSTANTE tauP ####

def calibrar_potencia_critica(sujeto, p0_cal, obj_1000m=None, f_inf=None):
    """Calibra Pcp <= P0 (con obj_1000m o fracción f_inf) y calcula tauP"""
    w0 = float(sujeto.get("W0_prime", 0.0))                                     #Obtiene reserva anaeróbica inicial W'_0 [J]

    if obj_1000m is not None:                                                   #Si existe tiempo objetivo para 1000 m, calibra Pcp por bisección
        def residuo_pcp(pcp_candidata):                                         #Define residuo del tiempo de 1000 m en función de Pcp candidata
            p = dict(sujeto)                                                    #Copia los parametros base del sujeto
            p["P0"] = float(p0_cal)                                             #Fija la potencia inicial ya calibrada [W]
            p["Pcp"] = float(pcp_candidata)                                     #Asigna la potencia critica candidata [W]

            if w0 > 0.0 and float(p0_cal) > float(pcp_candidata):               #Verifica si hay reserva positiva y P0 > Pcp
                p["tauP"] = w0 / (float(p0_cal) - float(pcp_candidata))         #Calcula tauP correspondiente a Pcp candidata [s]
            else:                                                               #En caso contrario
                p["tauP"] = 15.0                                                #Asigna constante temporal de respaldo de 15.0 s

            sim = _simular_rk4(p, x_meta=1000.0, t_max=600.0, dt=0.02)          #Simula prueba de 1000 m con horizonte de 600 s y dt = 0.02 s
            if sim["ok"] and sim["meta"]:                                       #Verifica si se alcanzó la meta de 1000 m validamente
                return sim["t_meta"] - float(obj_1000m)                         #Devuelve diferencia entre tiempo en 1000 m simulado y objetivo [s]
            return 600.0 - float(obj_1000m)                                     #Devuelve residuo usando t_max si no llegó a 1000 m en 600 s

        try:                                                                    #Intenta calibrar Pcp mediante bisección en [150 W, 0.99 * p0_cal]
            pcp_cal, _, _ = _biseccion(residuo_pcp, 150.0, 0.99 * float(p0_cal), tol=1e-2)  #Busca raiz con tolerancia 0.01 s
        except ValueError:                                                      #Si no hay cambio de signo en el intervalo de busqueda
            factor = float(f_inf) if f_inf is not None else 0.55                #Toma f_inf si se dio o usa 0.55 por defecto
            pcp_cal = factor * float(p0_cal)                                    #Estima Pcp como fracción de p0_cal
    else:
        factor = float(f_inf) if f_inf is not None else 0.50                    #Toma f_inf si se dio o usa 0.50 por defecto
        pcp_cal = factor * float(p0_cal)                                        #Estima Pcp como fracción de p0_cal

    if w0 > 0.0 and float(p0_cal) > float(pcp_cal):                             #Calcula tauP definitivo si W'_0 > 0 y P0 > Pcp
        tau_p = w0 / (float(p0_cal) - float(pcp_cal))                           #Fórmula de constante de tiempo de fatiga tau_P [s]
    else:
        tau_p = float(sujeto.get("tauP", 10.0))                                 #Usa tauP existente en sujeto o 10.0 s por defecto

    return {"Pcp": float(pcp_cal), "tauP": float(tau_p)}                        #Devuelve potencia critica y constante tauP calibradas


#### PARTE (7.3): CALIBRACIÓN INTEGRAL Y VALIDACIÓN ####

def calibrar_reales_desde_csv(ruta_csv="/content/sujetos_parametros.csv"):
    """Lee los sujetos reales desde el CSV de la Fase 1, calibra parametros y valida"""
    df, sujetos = cargar_sujetos_csv( ruta_csv, devolver_df=True )              #Carga el DataFrame de sujetos desde el archivo CSV

    metas = {                                                                   #Diccionario con objetivos por sujeto real
        "usain bolt": {                                                         #Clave normalizada para Usain Bolt
            "modo": "tiempo_100m",                                              #Calibra P0 usando tiempo en 100 m
            "obj_p0": 9.58,                                                     #Marca objetivo de 9.58 s en 100 m
            "obj_1000m": 131.96,                                                #Tiempo objetivo de referencia en 1000 m [s]
            "f_inf": 0.55,                                                      #Fracción asintótica inicial Pcp/P0
            "w": 0.9,                                                           #Velocidad del viento de referencia [m/s]
            "W0": 15000.0,                                                      #Reserva anaeróbica por defecto [J]
        },
        "florence joyner": {                                                    #Clave normalizada para Florence Griffith-Joyner
            "modo": "tiempo_100m",                                              #Calibra P0 usando tiempo en 100 m
            "obj_p0": 10.49,                                                    #Marca objetivo de 10.49 s en 100 m
            "obj_1000m": 148.98,                                                #Tiempo objetivo de referencia en 1000 m [s]
            "f_inf": 0.55,                                                      #Fracción asintótica inicial Pcp/P0
            "w": 0.0,                                                           #Sin viento [m/s]
            "W0": 11000.0,                                                      #Reserva anaeróbica por defecto [J]
        },
        "guepardo": {                                                           #Clave normalizada para Guepardo
            "modo": "velocidad_3s",                                             #Calibra P0 usando velocidad alcanzada a los 3 s
            "obj_p0": 100.0 / 3.6,                                              #Velocidad objetivo a los 3 s convertida a m/s
            "obj_1000m": None,                                                  #Sin objetivo de 1000 m
            "f_inf": 0.25,                                                      #Fracción asintótica Pcp/P0
            "w": 0.0,                                                           #Sin viento [m/s]
            "W0": 12000.0,                                                      #Reserva anaeróbica por defecto [J]
        },
        "berrendo": {                                                           #Clave normalizada para Berrendo
            "modo": "velocidad_max",                                            #Calibra P0 usando velocidad maxima alcanzada
            "obj_p0": 88.5 / 3.6,                                               #Velocidad maxima objetivo convertida de km/h a m/s
            "obj_1000m": None,                                                  #Sin objetivo de 1000 m
            "f_inf": 0.75,                                                      #Fracción asintótica Pcp/P0
            "w": 0.0,                                                           #Sin viento [m/s]
            "W0": 25000.0,                                                      #Reserva anaeróbica por defecto [J]
        },
    }

    calibrados = {}                                                             #Diccionario donde se guardaran los sujetos ya calibrados

    for _, fila in df.iterrows():                                               #Recorre cada fila del DataFrame leido del CSV
        clave = str(fila["nombre"]).strip().lower()                             #Normaliza el nombre del sujeto para buscarlo en metas
        if clave not in metas:                                                  #Si el sujeto no esta en la tabla de objetivos reales
            continue                                                            #Salta a la siguiente fila

        cfg = metas[clave]                                                      #Obtiene la configuración objetivo del sujeto actual
        w0_val = cfg["W0"]                                                      #Toma el valor de W'_0 por defecto desde metas

        if "W0_prime (J)" in df.columns and np.notna(fila["W0_prime (J)"]):     #Si el CSV trae W0_prime (J) no nulo
            w0_val = float(fila["W0_prime (J)"])                                #Sobrescribe w0_val con el dato del CSV

        base = {                                                                #Construye diccionario de parametros
            "m": float(fila["m (kg)"]),                                         #Masa del sujeto [kg]
            "Cd0": float(fila["Cd0"]),                                          #Coeficiente de arrastre base [-]
            "A": float(fila["A (m2)"]),                                         #Area frontal proyectada [m^2]
            "mu": float(fila["mu"]),                                            #Coeficiente de fricción estatica [-]
            "W0_prime": w0_val,                                                 #Reserva anaeróbica inicial W'_0 [J]
            "f_inf": cfg["f_inf"],                                              #Fracción asintótica Pcp/P0
            "w": float(cfg["w"]),                                               #Magnitud del viento [m/s]
            "theta": 0.0,                                                       #Angulo del viento [rad]
            "usar_fatiga": True,                                                #Activa el modelo de fatiga para sujetos reales
        }

        rcp_prev = calibrar_potencia_critica(                                   #Primera estimación de Pcp y tauP usando la P0 inicial del CSV
            dict(base, P0=float(fila["P0 (W)"])),                               #Pasa copia de base con P0 del CSV
            float(fila["P0 (W)"]),                                              #Potencia inicial de referencia [W]
            obj_1000m=cfg["obj_1000m"],                                         #Objetivo de 1000 m (si aplica)
            f_inf=cfg["f_inf"],                                                 #Fracción asintótica f_inf
        )
        base_con_pcp = dict(base, Pcp=rcp_prev["Pcp"], tauP=rcp_prev["tauP"])   #Combina base con la estimación previa de Pcp y tauP

        r0 = calibrar_potencia_inicial(base_con_pcp, cfg["obj_p0"], modo=cfg["modo"])  #Calibra P0 usando Pcp y tauP preliminares

        rcp = calibrar_potencia_critica(                                        #Recalibra Pcp y tauP tomando como base la nueva P0 calibrada
            base,                                                               #Diccionario base del sujeto
            r0["P0"],                                                           #Nueva potencia inicial calibrada [W]
            obj_1000m=cfg["obj_1000m"],                                         #Objetivo de 1000 m (si aplica)
            f_inf=cfg["f_inf"],                                                 #Fracción asintótica f_inf
        )

        base_final = dict(base, Pcp=rcp["Pcp"], tauP=rcp["tauP"])               #Combina base con Pcp y tauP recalibrados
        r0_final = calibrar_potencia_inicial(base_final, cfg["obj_p0"], modo=cfg["modo"])  #Ajusta P0 final con los valores de Pcp y tauP

        sujeto_cal = dict(                                                      #Arma el diccionario final completo del sujeto calibrado
            base_final,                                                         #Incluye parametros base y Pcp/tauP definitivos
            P0=r0_final["P0"],                                                  #Asigna P0 calibrada final [W]
            modo=cfg["modo"],                                                   #Guarda el modo de calibración utilizado
            obj=cfg["obj_p0"],                                                  #Guarda el valor objetivo experimental
        )
        calibrados[fila["nombre"]] = sujeto_cal                                 #Almacena el sujeto calibrado bajo su nombre original del CSV

        print(                                                                  #Imprime resumen de parametros calibrados para el sujeto
            f"{fila['nombre']:<26} | P0={sujeto_cal['P0']:7.1f} W "
            f"| Pcp={sujeto_cal['Pcp']:7.1f} W | tauP={sujeto_cal['tauP']:6.2f} s"
        )

    print("----------------------------------------------------------------------------------------")

    for nombre, p in calibrados.items():                                        #Recorre cada sujeto calibrado para validar su resultado
        sim = _simular_rk4(p, x_meta=100.0, t_max=60.0, dt=0.01)                #Ejecuta simulación base de 100 m
        if p["modo"] == "tiempo_100m":                                          #Validación para pruebas de tiempo en 100 m
            err = abs(sim["t_meta"] - p["obj"])                                 #Calcula error absoluto en segundos
            ok = sim["ok"] and (err < 0.05)                                     #Verifica validez numerica y tolerancia menor a 0.05 s
            estado = "PASS" if ok else "FAIL"                                   #Define etiqueta de resultado
            print(f"[{estado}] {nombre:<24} | t100={sim['t_meta']:.3f}s (err={err:.4f}s)")  #
        elif p["modo"] == "velocidad_3s":
            sim3 = _simular_rk4(p, x_meta=1000.0, t_max=3.0, dt=0.005)          #Simula exactamente hasta t = 3.0 s con dt = 0.005 s
            v_3s = float(sim3["v"][-1])                                         #Obtiene velocidad alcanzada en el ultimo paso (t = 3.0 s)
            err = abs(v_3s - p["obj"])                                          #Calcula error absoluto en m/s
            ok = sim3["ok"] and (err < 0.05)                                    #Verifica validez numerica y tolerancia menor a 0.05 m/s
            estado = "PASS" if ok else "FAIL"                                   #Define etiqueta de resultado
            print(f"[{estado}] {nombre:<24} | v(3s)={v_3s:.2f} m/s (err={err:.4f})")  # Muestra resultado de validación a los 3 s
        else:
            sim_max = _simular_rk4(p, x_meta=2000.0, t_max=60.0, dt=0.01)       #Simula hasta 2000 m o 60 s con dt = 0.01 s
            v_max = float(np.max(sim_max["v"]))                                 #Obtiene velocidad maxima alcanzada durante la simulación
            err = abs(v_max - p["obj"])                                         #Calcula error absoluto en m/s
            ok = sim_max["ok"] and (err < 0.25)                                 #Verifica validez numerica y tolerancia menor a 0.25 m/s
            estado = "PASS" if ok else "FAIL"                                   #Define etiqueta de resultado
            print(f"[{estado}] {nombre:<24} | v_max={v_max:.2f} m/s (err={err:.4f})")  # Muestra resultado de validación de velocidad maxima

    return calibrados                                                           #Devuelve el diccionario con todos los sujetos reales calibrados


if __name__ == "__main__":                                                      #Ejecuta el bloque solo si el archivo se corre
    sujetos_calibrados = calibrar_reales_desde_csv()                            #Corre la calibración y validación desde el CSV por defecto
