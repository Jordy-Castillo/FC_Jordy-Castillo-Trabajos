!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!! FASE 2: CONSTRUCCIÓN DEL MODULO DE FORTRAN !!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!! PARTE (2.1): CREAR EL MODULO Y DECLRAR LAS CONSTANTES !!!!

module modulo_dinamica
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer, parameter  :: dp = 8                                               !Precision doble estandar (IEEE real64)
    real(dp), parameter :: rho = 1.204_dp                                       !Densidad del aire [kg/m^3] (aire a 20 °C y nivel del mar)
    real(dp), parameter :: g   = 9.81_dp                                        !Aceleración de gravedad [m/s^2]
    real(dp), parameter :: cs  = 343.0_dp                                       !Velocidad del sonido [m/s]
    real(dp), parameter :: v0  = 1.0e-3_dp                                      !Constante de suavizado (v0 << P0/(mu*m*g)) [m/s] (evita dividir por 0)
    real(dp), parameter :: pi  = 4.0_dp*atan(1.0_dp)                            !Constante PI

    !Tabla transonica (M, F_TAB) para interpolacion lineal cerca de Mach 1
    !Para M < 0.70 el factor es 1.0 (sin efecto transonico). Entre 0.70 y 1.30
    !se modela un incremento moderado del coeficiente de arrastre alrededor de Mach 1.

    integer, parameter  :: N_MACH = 7
    real(dp), parameter :: M_TAB(N_MACH) = (/  0.00_dp, 0.70_dp, 0.85_dp, 0.95_dp, 1.00_dp, 1.05_dp, 1.30_dp /)
    real(dp), parameter :: F_TAB(N_MACH) = (/  1.00_dp, 1.00_dp, 1.04_dp, 1.10_dp, 1.18_dp, 1.22_dp, 1.15_dp /)

!! Interfaz abstracta para funciones reales f(x) usadas por biseccion_raiz en Fase 5 !!
    abstract interface                                           !Crea la estructura de funcion que sirve de molde para otras funciones reales
        function funcion_escalar_dp(x) result(fx)
            import :: dp
            implicit none
            real(dp), intent(in) :: x
            real(dp)             :: fx
        end function funcion_escalar_dp
    end interface

!!!! PARTE (2.2): FACTOR DE CORRECCION POR NUMERO DE MATCH F(M) !!!!

contains

    function factor_mach(M) result(f)
        real(dp), intent(in) :: M                                               !Numero de Mach de entrada (v/cs)
        real(dp)             :: f                                               !Factor multiplicador de arrastre devuelto
        integer              :: i                                               !Indice para recorrer los intervalos de la tabla
        real(dp)             :: t_interp                                        !Fraccion normalizada en [0, 1] para interpolar


        !! Si M es cero o negativo, retorna el primer valor de la tabla !!
        if (M <= 0.0_dp) then
            f = F_TAB(1)
            return
        end if


        !! Por debajo de Mach 0.7 no hay corrección transonica !!
        if (M < 0.70_dp) then
            f = 1.0_dp
            return
        end if


        !! Si M supera o iguala el ultimo valor, se satura en el ultimo valor !!
        if (M >= M_TAB(N_MACH)) then
            f = F_TAB(N_MACH)
            return
        end if

        f = F_TAB(N_MACH)                                                       !Valor por defecto antes de buscar el intervalo exacto

        !! Busca el intervalo [M_TAB(i), M_TAB(i+1)] donde cae M y aplica interpolación lineal... !!
        !! dada por f(M) = f_i + ((M - M_i) / (M_{i+1} - M_i)) * (f_{i+1} - f_i)                  !!

        do i = 1, N_MACH - 1
            if (M >= M_TAB(i) .and. M <= M_TAB(i + 1)) then
                if (abs(M_TAB(i + 1) - M_TAB(i)) > 0.0_dp) then
                    t_interp = (M - M_TAB(i)) / (M_TAB(i + 1) - M_TAB(i))
                    f = F_TAB(i) + t_interp * (F_TAB(i + 1) - F_TAB(i))
                else
                    f = F_TAB(i)                                                !Evita división por 0 si dos nodos de M coinciden
                end if
                exit                                                            !Se encontró el intervalo, entonces se sale del ciclo
            end if
        end do
    end function factor_mach


!!!! PARTE (2.3): POTENCIA INSTANTANEA, RESERVA DE ENERGIA, FRACCIÓN DE FATIGA Y FUERZA DE FATIGA !!!!

    function potencia_t(t, P0, Pcp, tauP, usar_fatiga) result(P)
        real(dp), intent(in) :: t                                               !Tiempo transcurrido [s]
        real(dp), intent(in) :: P0                                              !Potencia inicial maxima [W]
        real(dp), intent(in) :: Pcp                                             !Potencia critica sostenida [W]
        real(dp), intent(in) :: tauP                                            !Constante temporal de decaimiento de potencia [s]
        logical,  intent(in) :: usar_fatiga                                     !Activa (.true.) o desactiva (.false.) la fatiga
        real(dp)             :: P                                               !Potencia instantanea resultante [W]
        real(dp)             :: exp_term                                        !Termino exponencial exp(-t / tauP)

        !! Caso sin fatiga o con potencia constante igual a P0 !!
        if (.not. usar_fatiga .or. tauP <= 0.0_dp .or. P0 <= Pcp) then
            P = P0
            return
        end if

        !! Al inicio de (t <= 0) la potencia es exactamente P0 !!
        if (t <= 0.0_dp) then
            P = P0
            return
        end if

        !! El decaimiento exponencial de P0 hacia Pcp con constante de tiempo tauP !!
        exp_term = exp(-t / tauP)
        P = Pcp + (P0 - Pcp) * exp_term

        !! Cota de seguridad fisica en donde P(t) nunca debe caer por debajo de Pcp !!
        if (P < Pcp) P = Pcp
    end function potencia_t


    function reserva_energia(t, W0_prime, tauP, usar_fatiga) result(W_prime)    !reserva de energia restante W'(t) [J] en el instante t
        real(dp), intent(in) :: t                                               !Tiempo transcurrido [s]
        real(dp), intent(in) :: W0_prime                                        !Reserva inicial de energia [J]
        real(dp), intent(in) :: tauP                                            !Constante temporal de fatiga [s]
        logical,  intent(in) :: usar_fatiga                                     !Activa (.true.) o desactiva (.false.) la fatiga
        real(dp)             :: W_prime                                         !Reserva de energia restante en t [J]

        !! Si no hay fatiga o los parametros no son positivos, conserva W0_prime !!
        if (.not. usar_fatiga .or. tauP <= 0.0_dp .or. W0_prime <= 0.0_dp) then
            W_prime = max(0.0_dp, W0_prime)
            return
        end if

        !! En t <= 0 no se ha consumido nada de la reserva inicial !!
        if (t <= 0.0_dp) then
            W_prime = W0_prime
            return
        end if

        !! Disminución exponencial de la reserva de energia !!
        W_prime = W0_prime * exp(-t / tauP)

        !! Evitar valores negativos por redondeo numerico inesperado !!
        if (W_prime < 0.0_dp) W_prime = 0.0_dp
    end function reserva_energia

    function fraccion_fatiga(W_prime, W0_prime) result(phi)                     !Fracción consumida de la reserva de energia phi(t)
        real(dp), intent(in) :: W_prime                                         !Reserva restante en el instante actual [J]
        real(dp), intent(in) :: W0_prime                                        !Reserva inicial de energia [J]
        real(dp)             :: phi                                             !Fracción consumida [adimensional, entre 0 y 1]
                                                                                !phi = 0 es reserva intacta, phi = 1 es reserva agotada

        !! Si no hay reserva inicial definida, la fracción consumida es 0 !!
        if (W0_prime <= 0.0_dp) then
            phi = 0.0_dp
            return
        end if

        phi = 1.0_dp - (W_prime / W0_prime)                                     !Definimos la ecuacion de la fraccion de reserva consumida

        !! Acotar phi dentro de [0, 1] en pequeñas imprecisiones !!
        if (phi < 0.0_dp) phi = 0.0_dp
        if (phi > 1.0_dp) phi = 1.0_dp
    end function fraccion_fatiga


    function fuerza_fatiga(v, P, P0) result(F_fat)                              !fuerza propulsora perdida por fatiga en la rama de potencia [N]
        real(dp), intent(in) :: v                                               !Velocidad actual del corredor [m/s]
        real(dp), intent(in) :: P                                               !Potencia actual P(t) [W]
        real(dp), intent(in) :: P0                                              !Potencia inicial [W]
        real(dp)             :: F_fat                                           !Fuerza perdida por fatiga [N]
        real(dp)             :: denom                                           !Denominador suavizado v + v0 [m/s]


        !! Evitar denominadores nulos o cercanos a cero con un rango de seguridad !!
        denom = max(v + v0, 1.0e-12_dp)

        !! Solo se pierde la fuerza por fatiga cuando la potencia actual es < P0 !!
        if (P0 > P) then
            F_fat = (P0 - P) / denom
        else
            F_fat = 0.0_dp
        end if
    end function fuerza_fatiga

!!!! PARTE (2.4): FUERZA DE PROPULSION CON LIMITE DE TRACCIÓN Y SUAVIZADO DE V0 !!!!

    function fuerza_propulsion(v, P, m, mu) result(F_prop)                      !Fuerza propulsora efectiva F_prop [N] a lo largo de la pista
        real(dp), intent(in) :: v                                               !Velocidad actual del sujeto [m/s]
        real(dp), intent(in) :: P                                               !Potencia mecanica disponible P(t) [W]
        real(dp), intent(in) :: m                                               !Masa del sujeto [kg]
        real(dp), intent(in) :: mu                                              !Coeficiente de fricción estatica suelo-sujeto
        real(dp)             :: F_prop                                          !Fuerza propulsora resultante [N]
        real(dp)             :: F_traccion                                      !Limite maximo de fuerza por tracción estatica [N]
        real(dp)             :: F_potencia                                      !Fuerza impulsada por potencia [N]
        real(dp)             :: denom                                           !Denominador suavizado v + v0 [m/s]

        !! Fuerza maxima que el contacto con el suelo puede sostener sin deslizarse !!
        F_traccion = mu * m * g

        !! Se añade un v0 para evitar división por cero !!
        denom = max(v + v0, 1.0e-12_dp)
        F_potencia = P / denom

        !! Se toma el menor de ambos limites, la tracción al arrancar y potencia al ganar velocidad !!
        F_prop = min(F_traccion, F_potencia)

        !! La fuerza propulsora no puede ser negativa, asi que se crea una cota !!
        if (F_prop < 0.0_dp) F_prop = 0.0_dp
    end function fuerza_propulsion

!!!! PARTE (2.5): FUERZA DE RESISTENCIA AERODINAMICA !!!!

    subroutine fuerza_resistencia(v, w, theta, Cd0, A, F_res_x, F_res_y)        !resistencia aerodinamica (viento y factor de Mach)
        real(dp), intent(in) :: v                                               !velocidad [m/s]
        real(dp), intent(in) :: w                                               !Viento [m/s]
        real(dp), intent(in) :: theta                                           !Angulo [rad]
        real(dp), intent(in) :: Cd0                                             !Coeficiente de arrastre base [-]
        real(dp), intent(in) :: A                                               !Area [m^2]
        real(dp), intent(out)           :: F_res_x                              !Arrastre longitudinal [N]
        real(dp), intent(out), optional :: F_res_y                              !Arrastre lateral opcional [N]
        real(dp) :: v_rel_x                                                     !Componente x de la velocidad del aire respecto al sujeto [m/s]
        real(dp) :: v_rel_y                                                     !Componente y de la velocidad del aire respecto al sujeto [m/s]
        real(dp) :: v_rel_mag                                                   !Magnitud del vector velocidad relativa |v_rel| [m/s]
        real(dp) :: M_rel                                                       !Numero de Mach relativo (|v_rel| / cs) [-]
        real(dp) :: f_M                                                         !Multiplicador transonico de factor_mach [-]
        real(dp) :: Cd_eff                                                      !Coeficiente de arrastre efectivo Cd0 * f(M) [-]

        !! Componentes de la velocidad del aire respecto al corredor !!
        v_rel_x = v - w * cos(theta)
        v_rel_y = -w * sin(theta)

        !! Magnitud de la velocidad relativa del aire !!
        v_rel_mag = sqrt(v_rel_x * v_rel_x + v_rel_y * v_rel_y)

        !! Numero de Mach relativo y ajuste del coeficiente de arrastre !!
        M_rel = v_rel_mag / cs
        f_M = factor_mach(M_rel)
        Cd_eff = Cd0 * f_M

        !! Componente longitudinal del arrastre aerodinamico a lo largo de la pista !!
        F_res_x = 0.5_dp * Cd_eff * rho * A * v_rel_mag * v_rel_x

        !! Componente lateral opcional para comprobar la restricción de fricción lateral !!
        if (present(F_res_y)) then
            F_res_y = 0.5_dp * Cd_eff * rho * A * v_rel_mag * v_rel_y
        end if
    end subroutine fuerza_resistencia

!!!! PARTE (2.6): ACELERACIÓN INSTANTANEA a(t) = (F_prop - F_res_x) / m !!!!

    function aceleracion(F_prop, F_res_x, m) result(a)
        real(dp), intent(in) :: F_prop                                          !Fuerza propulsora [N]
        real(dp), intent(in) :: F_res_x                                         !Resistencia aerodinamica en dirección x [N]
        real(dp), intent(in) :: m                                               !Masa del sujeto [kg]
        real(dp)             :: a                                               !Aceleración resultante [m/s^2]

        !! Proteger en el caso de masas nulas o incoherentes antes de dividir !!
        if (m > 0.0_dp) then
            a = (F_prop - F_res_x) / m
        else
            a = 0.0_dp
        end if
    end function aceleracion

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!! FASE 3: CONSTRUCCIÓN DE ECUACIONES DIFERENCIALES !!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!! PARTE (3.3):INICIALIZAR TIEMPO t0 Y VECTOR DE ESTADO y0 !!!!

    subroutine condiciones_iniciales(P0, Pcp, tauP, usar_fatiga, t0, y0, W0_prime)
        real(dp), intent(in)  :: P0, Pcp, tauP                                  !Potencias [W] y constante tauP [s]
        logical, intent(in)   :: usar_fatiga                                    !Activa o desactiva el modelo de fatiga
        real(dp), intent(out) :: t0                                             !Tiempo inicial [s]
        real(dp), intent(out) :: y0(3)                                          !Vector inicial [x(0), v(0), W'(0)]
        real(dp), intent(out) :: W0_prime                                       !Reserva inicial de energia [J]

        t0 = 0.0_dp                                                             !Comienza la carrera en t = 0 s
        !! Si hay fatiga activa, P0 > Pcp y tauP > 0, la reserva inicial es W0_prime !!
        if (usar_fatiga .and. (tauP > 0.0_dp) .and. (P0 > Pcp)) then
            W0_prime = tauP * (P0 - Pcp)
        else
            W0_prime = 0.0_dp
        end if

        y0(1) = 0.0_dp                                                          !Posición inicial x(0) = 0 m
        y0(2) = 0.0_dp                                                          !Velocidad inicial v(0) = 0 m/s
        y0(3) = W0_prime                                                        !Reserva inicial W'(0) = W'_0 [J]

    end subroutine condiciones_iniciales

!!!! PARTE (3.2): LADO DERECHO DEL SISTEMA DE 3 EDOS DY/DT=F(t,y) !!!!

    subroutine rhs_edo(t, y, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, dydt)
        real(dp), intent(in)  :: t                                              !Tiempo actual [s]
        real(dp), intent(in)  :: y(3)                                           !Estado actual [x, v, W']
        real(dp), intent(in)  :: m                                              !Masa del sujeto [kg]
        real(dp), intent(in)  :: Cd0                                            !Coeficiente de arrastre base [-]
        real(dp), intent(in)  :: A                                              !Area frontal transversal [m^2]
        real(dp), intent(in)  :: P0                                             !Potencia inicial [W]
        real(dp), intent(in)  :: Pcp                                            !Potencia critica [W]
        real(dp), intent(in)  :: tauP                                           !Constante temporal de fatiga [s]
        real(dp), intent(in)  :: mu                                             !Coeficiente de fricción [-]
        real(dp), intent(in)  :: w                                              !Magnitud del viento [m/s]
        real(dp), intent(in)  :: theta                                          !Direccion del viento [rad]
        logical, intent(in)   :: usar_fatiga                                    !Activa o desactiva la fatiga
        real(dp), intent(out) :: dydt(3)                                        !Derivadas [dx/dt, dv/dt, dW'/dt]

        real(dp) :: x_act, v_act, W_act                                         !Variables desempaquetadas del estado
        real(dp) :: P_act                                                       !Potencia instantanea P(t) [W]
        real(dp) :: F_prop, F_res_x, a_act                                      !Fuerzas [N] y aceleración [m/s^2]
        real(dp) :: dW_dt                                                       !Tasa de cambio de la reserva [W = J/s]

        !! Leer el tiempo actual y obtener posición, velocidad y reserva de energia !!
        x_act = y(1)
        v_act = y(2)
        W_act = y(3)

        !! Calcular la potencia instantanea P(t) usando la función de la Fase 2 !!
        P_act = potencia_t(t, P0, Pcp, tauP, usar_fatiga)

        !! Calcular la fuerza propulsora (con limite de tracción y suavizado v0) !!
        F_prop = fuerza_propulsion(v_act, P_act, m, mu)

        !! Calcular la resistencia aerodinamica longitudinal con viento y factor de Mach !!
        call fuerza_resistencia(v_act, w, theta, Cd0, A, F_res_x)

        !! Calcular la aceleración instantanea dv/dt = (F_prop - F_res_x) / m !!
        a_act = aceleracion(F_prop, F_res_x, m)

        !! Calcular la variación de la reserva de energia dW'/dt = -(P - Pcp) !!
        if (usar_fatiga .and. (tauP > 0.0_dp) .and. (P0 > Pcp)) then
            dW_dt = -(P_act - Pcp)
        else
            dW_dt = 0.0_dp
        end if

        !! Devolver las tres derivadas !!
        dydt(1) = v_act
        dydt(2) = a_act
        dydt(3) = dW_dt
    end subroutine rhs_edo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!! FASE 4: IMPLEMENTACIÓN DE METODOS EULER Y RK4 !!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!! PARTE (4.1): METODO DE EULER !!!!

    subroutine paso_euler(t, y, dt, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, y_nuevo, t_nuevo)
        real(dp), intent(in)  :: t                                              !Tiempo actual [s]
        real(dp), intent(in)  :: y(3)                                           !Estado actual [x, v, W']
        real(dp), intent(in)  :: dt                                             !Paso temporal [s]
        real(dp), intent(in)  :: m                                              !Masa [kg]
        real(dp), intent(in)  :: Cd0                                            !Coeficiente de arrastre base [-]
        real(dp), intent(in)  :: A                                              !Area frontal [m^2]
        real(dp), intent(in)  :: P0                                             !Potencia inicial [W]
        real(dp), intent(in)  :: Pcp                                            !Potencia critica [W]
        real(dp), intent(in)  :: tauP                                           !Constante temporal de fatiga [s]
        real(dp), intent(in)  :: mu                                             !Coeficiente de fricción [-]
        real(dp), intent(in)  :: w                                              !Magnitud del viento [m/s]
        real(dp), intent(in)  :: theta                                          !Angulo del viento [rad]
        logical,  intent(in)  :: usar_fatiga                                    !Activa o desactiva la fatiga
        real(dp), intent(out) :: y_nuevo(3)                                     !Estado siguiente [x_{n+1}, v_{n+1}, W'_{n+1}]
        real(dp), intent(out) :: t_nuevo                                        !Tiempo siguiente t_n + dt [s]
        real(dp)              :: dydt(3)                                        !Derivadas [dx/dt, dv/dt, dW'/dt] en (t, y)

        !! Evaluar las derivadas del sistema en el estado actual !!
        call rhs_edo(t, y, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, dydt)

        y_nuevo = y + dt * dydt                                                 !Avanzar cada componente
        t_nuevo = t + dt                                                        !Actualizar el tiempo
    end subroutine paso_euler

!!!! PARTE (4.2): METODO DE RUNGE-KUTTA DE ORDEN 4 !!!!

    subroutine paso_rk4(t, y, dt, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, y_nuevo, t_nuevo)
        real(dp), intent(in)  :: t                                              !Tiempo inicial del paso [s]
        real(dp), intent(in)  :: y(3)                                           !Estado inicial del paso [x, v, W']
        real(dp), intent(in)  :: dt                                             !Paso temporal [s]
        real(dp), intent(in)  :: m                                              !Masa [kg]
        real(dp), intent(in)  :: Cd0                                            !Coeficiente de arrastre base [-]
        real(dp), intent(in)  :: A                                              !Area frontal [m^2]
        real(dp), intent(in)  :: P0                                             !Potencia inicial [W]
        real(dp), intent(in)  :: Pcp                                            !Potencia critica [W]
        real(dp), intent(in)  :: tauP                                           !Constante temporal de fatiga [s]
        real(dp), intent(in)  :: mu                                             !Coeficiente de fricción [-]
        real(dp), intent(in)  :: w                                              !Magnitud del viento [m/s]
        real(dp), intent(in)  :: theta                                          !Angulo del viento [rad]
        logical,  intent(in)  :: usar_fatiga                                    !Activa o desactiva la fatiga
        real(dp), intent(out) :: y_nuevo(3)                                     !Estado en t + dt
        real(dp), intent(out) :: t_nuevo                                        !Tiempo avanzado t + dt [s]

        real(dp) :: k1(3), k2(3), k3(3), k4(3)                                  !Cuatro pendientes vectoriales de tamaño 3
        real(dp) :: y_temp(3), t_temp                                           !Variables temporales intermedias

        !! k1 = f(t_n, y_n)
        call rhs_edo(t, y, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, k1)

        !! k2 = f(t_n + dt/2, y_n + (dt/2)*k1)
        t_temp = t + 0.5_dp * dt
        y_temp = y + 0.5_dp * dt * k1
        call rhs_edo(t_temp, y_temp, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, k2)

        !! k3 = f(t_n + dt/2, y_n + (dt/2)*k2)
        t_temp = t + 0.5_dp * dt
        y_temp = y + 0.5_dp * dt * k2
        call rhs_edo(t_temp, y_temp, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, k3)

        !! k4 = f(t_n + dt, y_n + dt*k3)
        t_temp = t + dt
        y_temp = y + dt * k3
        call rhs_edo(t_temp, y_temp, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, k4)

        !! Combinación de cuarto orden !!
        y_nuevo = y + (dt / 6.0_dp) * (k1 + 2.0_dp * k2 + 2.0_dp * k3 + k4)

        !! Avanzar el tiempo !!
        t_nuevo = t + dt
    end subroutine paso_rk4

!!!! PARTE (4.3): INTEGRADOR DE TRAYECTORIA CON PASO FIJO dt !!!!

    subroutine integrar_trayectoria(m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, x_meta, t_max, dt, metodo, &
                                    max_pasos, n_pasos, t_arr, x_arr, v_arr, a_arr, P_arr, W_arr, alcanzo_meta, estado_ok)

        real(dp), intent(in)  :: m, Cd0, A, P0, Pcp, tauP, mu, w, theta         !Parametros
        logical,  intent(in)  :: usar_fatiga                                    !Activa o desactiva la fatiga
        real(dp), intent(in)  :: x_meta, t_max, dt                              !Condiciones de finalización
        integer,  intent(in)  :: metodo, max_pasos                              !Metodo de integracion (1 o 2)
        integer,  intent(out) :: n_pasos                                        !numero de pasos
        logical,  intent(out) :: alcanzo_meta, estado_ok                        !Indicadores de finalización
        real(dp), intent(out) :: t_arr(max_pasos)                               !Arreglos de salida para t
        real(dp), intent(out) :: x_arr(max_pasos)                               !Arreglos de salida para x
        real(dp), intent(out) :: v_arr(max_pasos)                               !Arreglos de salida para v
        real(dp), intent(out) :: a_arr(max_pasos)                               !Arreglos de salida para a
        real(dp), intent(out) :: P_arr(max_pasos)                               !Arreglos de salida para P
        real(dp), intent(out) :: W_arr(max_pasos)                               !Arreglos de salida para W

        real(dp) :: t, y(3), t_sig, y_sig(3), W0_prime                          !Variables temporales
        real(dp) :: P_inst, F_prop, F_res_x, a_inst                             !Variables iniciales/instantaneas
        integer  :: idx, i                                                      !Indice de paso actual

        !! Inicializar arreglos de salida en cero para evitar sobrecargar memoria !!
        t_arr = 0.0_dp; x_arr = 0.0_dp; v_arr = 0.0_dp
        a_arr = 0.0_dp; P_arr = 0.0_dp; W_arr = 0.0_dp
        n_pasos = 0
        alcanzo_meta = .false.
        estado_ok = .true.

        !! Validar parametros basicos !!
        if (dt <= 0.0_dp .or. t_max <= 0.0_dp .or. max_pasos < 1) then
            estado_ok = .false.
            return
        end if

        !! Condiciones iniciales !!
        call condiciones_iniciales(P0, Pcp, tauP, usar_fatiga, t, y, W0_prime)

        !! Calcular magnitudes iniciales y guardar en indice 1 !!
        P_inst = potencia_t(t, P0, Pcp, tauP, usar_fatiga)
        F_prop = fuerza_propulsion(y(2), P_inst, m, mu)
        call fuerza_resistencia(y(2), w, theta, Cd0, A, F_res_x)
        a_inst = aceleracion(F_prop, F_res_x, m)

        idx = 1
        t_arr(idx) = t
        x_arr(idx) = y(1)
        v_arr(idx) = y(2)
        a_arr(idx) = a_inst
        P_arr(idx) = P_inst
        W_arr(idx) = y(3)
        n_pasos = idx

        !! Comprobar si la meta ya es 0 o menor !!
        if (y(1) >= x_meta) then
            alcanzo_meta = .true.
            return
        end if

        !! Bucle principal de integración !!
        do while (y(1) < x_meta .and. t < t_max .and. idx < max_pasos)

            if (metodo == 1) then
                call paso_euler(t, y, dt, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, y_sig, t_sig)
            else if (metodo == 2) then
                call paso_rk4(t, y, dt, m, Cd0, A, P0, Pcp, tauP, mu, w, theta, usar_fatiga, y_sig, t_sig)
            else
                estado_ok = .false.                                             !Metodo no reconocido
                return
            end if

            !! Control de valores no finitos !!
            if (.not. ieee_is_finite(t_sig)) then
                estado_ok = .false.
                exit
            end if
            do i = 1, 3
                if (.not. ieee_is_finite(y_sig(i))) then
                    estado_ok = .false.
                    exit
                end if
            end do
            if (.not. estado_ok) exit

            !! Avanzar estado y tiempo !!
            t = t_sig
            y = y_sig

            !! Evaluar variables derivadas en el nuevo instante !!
            P_inst = potencia_t(t, P0, Pcp, tauP, usar_fatiga)
            F_prop = fuerza_propulsion(y(2), P_inst, m, mu)
            call fuerza_resistencia(y(2), w, theta, Cd0, A, F_res_x)
            a_inst = aceleracion(F_prop, F_res_x, m)

            if (.not. ieee_is_finite(a_inst) .or. .not. ieee_is_finite(P_inst)) then
                estado_ok = .false.
                exit
            end if

            !! Guardar paso actual !!
            idx = idx + 1
            t_arr(idx) = t
            x_arr(idx) = y(1)
            v_arr(idx) = y(2)
            a_arr(idx) = a_inst
            P_arr(idx) = P_inst
            W_arr(idx) = y(3)
            n_pasos = idx

        end do

        !! Indicar si se alcanzó la distancia objetivo
        alcanzo_meta = (y(1) >= x_meta)
    end subroutine integrar_trayectoria

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!! FASE 5: IMPLEMENTACIÓN DE BISECCIÓN E INTERPOLACIÓN !!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!! PARTE (5.4): INTERPOLACION LINEAL DEL INSTANTE Y VARIABLES !!!!

    subroutine instante_distancia(t1, x1, v1, W1, t2, x2, v2, W2, x_meta, t_meta, v_meta, W_meta)
        real(dp), intent(in)  :: t1, x1, v1, W1                                 !Estado en el paso n (antes de la meta)
        real(dp), intent(in)  :: t2, x2, v2, W2                                 !Estado en el paso n+1 (al cruzar la meta)
        real(dp), intent(in)  :: x_meta                                         !Distancia objetivo [m]
        real(dp), intent(out) :: t_meta, v_meta, W_meta                         !Valores interpolados en x_meta
        real(dp) :: dx, alpha                                                   !Ancho del tramo y fracción interpolada

        dx = x2 - x1                                                            !Desplazamiento ocurrido en el ultimo paso
        if (abs(dx) > 1.0e-14_dp) then
            alpha = (x_meta - x1) / dx                                          !Fracción del intervalo [x1, x2] donde cae x_meta
        else
            alpha = 0.0_dp                                                      !Evita división por cero si x2 == x1
        end if

        !! Acota alpha a [0, 1] por seguridad de redondeos !!
        if (alpha < 0.0_dp) alpha = 0.0_dp
        if (alpha > 1.0_dp) alpha = 1.0_dp

        !! Interpolación lineal en tiempo, velocidad y reserva de energia !!
        t_meta = t1 + alpha * (t2 - t1)
        v_meta = v1 + alpha * (v2 - v1)
        W_meta = W1 + alpha * (W2 - W1)
    end subroutine instante_distancia

!!!! PARTE (5.1): SUBRUTINA DE BUSQUEDA DE RAICES POR BISECCIÓN !!!!

    subroutine biseccion_raiz(f, a, b, tol, max_iter, raiz, iter_usadas, err_est, conv)
        procedure(funcion_escalar_dp) :: f                                      !Función escalar f(x) a resolver
        real(dp), intent(in)  :: a, b, tol                                      !Extremos iniciales y tolerancia
        integer,  intent(in)  :: max_iter                                       !Numero maximo de iteraciones
        real(dp), intent(out) :: raiz                                           !Aproximación de la raiz encontrada
        integer,  intent(out) :: iter_usadas                                    !Iteraciones ejecutadas
        real(dp), intent(out) :: err_est                                        !Estimación del error (semiamplitud final)
        logical,  intent(out) :: conv                                           !.true. si convergió; .false. si falló
        real(dp) :: izq, der, mid, f_izq, f_mid, f_der                          !Variables temporales
        integer  :: k                                                           !Contador de iteraciones

        !! Iniciar por defecto de las variables de salida !!
        raiz = 0.0_dp
        iter_usadas = 0
        err_est = abs(b - a)
        conv = .false.

        !! Validar parametros de control !!
        if (max_iter < 1 .or. tol <= 0.0_dp) return

        !! Ordena los extremos por si el llamador pasa b < a !!
        izq = min(a, b)
        der = max(a, b)

        !! Evalua la función en ambos extremos del intervalo inicial !!
        f_izq = f(izq)
        f_der = f(der)

        !! Si el extremo izquierdo ya es raiz exacta (abs(f_izq) <= 1.0e-15_dp), termina !!
        if (abs(f_izq) <= 1.0e-15_dp) then
            raiz = izq
            err_est = 0.0_dp
            conv = .true.
            return
        end if

        !! Si el extremo derecho ya es raiz exacta (f(der) == 1.0e-15), termina !!
        if (abs(f_der) <= 1.0e-15_dp) then
            raiz = der
            err_est = 0.0_dp
            conv = .true.
            return
        end if

        !! Teorema del valor intermedio si f(izq) y f(der) tienen el mismo !!
        if (f_izq * f_der > 0.0_dp) then
            conv = .false.
            return
        end if

        !! Bucle principal de bisección !!
        do k = 1, max_iter
            mid = 0.5_dp * (izq + der)                                          !Calcula el punto medio del intervalo actual
            f_mid = f(mid)                                                      !Evalua f en el punto medio
            err_est = 0.5_dp * (der - izq)                                      !Cota maxima de error: la mitad del ancho actual
            iter_usadas = k                                                     !Registra el numero de iteración completada

            !! Criterio de convergencia !!
            if (err_est <= tol .or. abs(f_mid) <= 1.0e-12_dp) then
                raiz = mid
                conv = .true.
                return
            end if

            !! Selecciona el subintervalo donde ocurre el cambio de signo !!
            if (f_izq * f_mid < 0.0_dp) then                                    !si f_izq y f_mid tienen signos opuestos, la raiz esta en [izq, mid]
                der = mid
                f_der = f_mid
            else                                                                !La raiz queda en [mid, der]
                izq = mid
                f_izq = f_mid
            end if
        end do

        !! Si se agotaron max_iter, devuelve el ultimo punto medio y su error !!
        raiz = 0.5_dp * (izq + der)
        err_est = 0.5_dp * (der - izq)
        conv = (err_est <= tol)                                                  !solo marca convergencia si cumple la tolerancia
    end subroutine biseccion_raiz

!!!! PARTE (5.2): VELOCIDAD TERMINAL TEORICA POR BISECCIÓN !!!!

    subroutine calcular_vterm_biseccion(m, Pcp, mu, Cd0, A, w, theta, &
                                        v_min, v_max, tol, max_iter, v_term, iter_usadas, err_est, conv)
        real(dp), intent(in)  :: m, Pcp, mu, Cd0, A, w, theta                   !ParAmetros
        real(dp), intent(in)  :: v_min, v_max, tol                              !Intervalo de busqueda [m/s] y tolerancia
        integer,  intent(in)  :: max_iter                                       !Maximo de iteraciones de bisección
        real(dp), intent(out) :: v_term, err_est                                !Velocidad terminal hallada y error estimado
        integer,  intent(out) :: iter_usadas                                    !Iteraciones utilizadas
        logical,  intent(out) :: conv                                           !Indicador de convergencia

        !! Invoca la rutina de bisección pasando la función interna residuo_vterm_local !!
        call biseccion_raiz(residuo_vterm_local, v_min, v_max, tol, max_iter, v_term, iter_usadas, err_est, conv)

    contains

        !! Función objetivo es G(v) = F_prop(v, Pcp) - F_res_x(v) !!
        function residuo_vterm_local(v_val) result(g_val)
            implicit none
            real(dp), intent(in) :: v_val                                       !Velocidad candidata [m/s]
            real(dp)             :: g_val                                       !Diferencia F_prop - F_res_x [N]
            real(dp)             :: f_prop_v, f_res_v                           !Fuerzas propulsora y de arrastre en v_val

            !! Componente longitudinal del arrastre aerodinamico !!
            f_prop_v = fuerza_propulsion(v_val, Pcp, m, mu)
            call fuerza_resistencia(v_val, w, theta, Cd0, A, f_res_v)
            g_val = f_prop_v - f_res_v
        end function residuo_vterm_local
    end subroutine calcular_vterm_biseccion

!!!! PARTE (5.3): CALIBRACIÓN DE POTENCIAS POR BISECCIÓN !!!!

    subroutine calibrar_p0_biseccion(m, Cd0, A, Pcp, tauP, mu, w, theta, usar_fatiga, &
                                     x_meta, t_objetivo, P0_min, P0_max, dt, t_max, &
                                     tol, max_iter, P0_cal, iter_usadas, err_est, conv)
        real(dp), intent(in)  :: m, Cd0, A, Pcp, tauP, mu, w, theta             !Parametros del corredor y viento
        logical,  intent(in)  :: usar_fatiga                                    !Activa/desactiva fatiga durante la prueba
        real(dp), intent(in)  :: x_meta, t_objetivo, P0_min, P0_max             !Meta [m], tiempo objetivo [s] y cota de P0
        real(dp), intent(in)  :: dt, t_max, tol                                 !Paso temporal, tiempo max. y tolerancia
        integer,  intent(in)  :: max_iter                                       !MAximo de iteraciones de bisección
        real(dp), intent(out) :: P0_cal, err_est                                !Potencia inicial calibrada [W] y error
        integer,  intent(out) :: iter_usadas                                    !Iteraciones empleadas
        logical,  intent(out) :: conv                                           !Estado de convergencia

        !! Resuelve residuo_p0_local(P0) = 0 mediante bisección !!
        call biseccion_raiz(residuo_p0_local, P0_min, P0_max, tol, max_iter, P0_cal, iter_usadas, err_est, conv)

    contains

        function residuo_p0_local(p0_cand) result(g_t)
            implicit none
            real(dp), intent(in) :: p0_cand                                     !Potencia inicial candidata [W]
            real(dp)             :: g_t                                         !Residuo del tiempo [s]
            integer, parameter :: MAX_PASOS_CAL = 200000                        !Tamaño maximo de arreglos de trayectoria
            integer  :: n_pasos, k_cruce                                        !Total de pasos simulados e indice de cruce
            logical  :: alcanzo_meta, estado_ok                                 !Llegada y validez numerica
            integer  :: idx_cruce                                               !Indice de cruce para iterar

            !! Se añade el atributo SAVE para forzar la asignación explicita y silenciar la advertencia de Gfortran !!
            real(dp), save :: t_arr(MAX_PASOS_CAL), x_arr(MAX_PASOS_CAL), v_arr(MAX_PASOS_CAL)     !Series t, x, v
            real(dp), save :: a_arr(MAX_PASOS_CAL), P_arr(MAX_PASOS_CAL), W_arr(MAX_PASOS_CAL)     !Series a, P, W'
            real(dp) :: t_meta, v_meta, W_meta

            !! Simula la trayectoria completa usando RK4 con p0_cand !!
            call integrar_trayectoria(m, Cd0, A, p0_cand, Pcp, tauP, mu, w, theta, usar_fatiga, &
                                      x_meta, t_max, dt, 2, MAX_PASOS_CAL, &
                                      n_pasos, t_arr, x_arr, v_arr, a_arr, P_arr, W_arr, alcanzo_meta, estado_ok)

            !! Si la simulación falló o no llegó a x_meta dentro de t_max !!
            if (.not. estado_ok .or. .not. alcanzo_meta .or. n_pasos < 2) then
                g_t = t_max - t_objetivo
                return
            end if

            !! Busca el primer paso donde x_arr alcanza o supera la distancia objetivo x_meta !!
            k_cruce = n_pasos                                                   !evitar confusiones o posibles errores
            do idx_cruce = 2, n_pasos
                if (x_arr(idx_cruce) >= x_meta) then
                    k_cruce = idx_cruce
                    exit
                end if
            end do

            !! Interpola linealmente entre el paso anterior y el actual...     !!
            !! ... para obtener el instante exacto t_meta en que x(t) = x_meta !!
            call instante_distancia(t_arr(k_cruce - 1), x_arr(k_cruce - 1), &
                                    v_arr(k_cruce - 1), W_arr(k_cruce - 1), t_arr(k_cruce), x_arr(k_cruce), &
                                    v_arr(k_cruce), W_arr(k_cruce), x_meta, t_meta, v_meta, W_meta)

            g_t = t_meta - t_objetivo
        end function residuo_p0_local
    end subroutine calibrar_p0_biseccion


    subroutine calibrar_pcp_biseccion(m, Cd0, A, P0, tauP, mu, w, theta, usar_fatiga, &
                                      x_meta, t_objetivo, Pcp_min, Pcp_max, dt, t_max, &
                                      tol, max_iter, Pcp_cal, iter_usadas, err_est, conv)
        real(dp), intent(in)  :: m, Cd0, A, P0, tauP, mu, w, theta              !Parametros fisicos y de viento
        logical,  intent(in)  :: usar_fatiga                                    !Debe ser .true. para evaluar fatiga
        real(dp), intent(in)  :: x_meta, t_objetivo, Pcp_min, Pcp_max           !Meta, tiempo objetivo y rango Pcp
        real(dp), intent(in)  :: dt, t_max, tol                                 !Paso temporal, tiempo maximo y tolerancia
        integer,  intent(in)  :: max_iter                                       !Maximo de iteracciones
        real(dp), intent(out) :: Pcp_cal, err_est                               !Potencia critica calibrada [W] y error
        integer,  intent(out) :: iter_usadas                                    !Iteraciones ejecutadas
        logical,  intent(out) :: conv                                           !Estado de convergencia
        real(dp)              :: cota_sup                                       !Limite superior efectivo para Pcp

        !! Restriccion fisica del modelo (la potencia critica no puede pasar P0) !!
        cota_sup = min(Pcp_max, P0)

        !! Ejectuar biseccion sobre residuo_p0_local en [Pcp_min, cota_sup] !!
        call biseccion_raiz(residuo_pcp_local, Pcp_min, cota_sup, tol, max_iter, Pcp_cal, iter_usadas, err_est, conv)

    contains

        !! Evalua G(Pcp) = t_meta(Pcp) - t_objetivo para una potencia critica candidata pcp_cand !!
        function residuo_pcp_local(pcp_cand) result(g_t)
            implicit none
            real(dp), intent(in) :: pcp_cand                                    !Potencia critica candidata [W]
            real(dp)             :: g_t                                         !Residuo del tiempo [s]

            integer, parameter :: MAX_PASOS_CAL = 200000                        !capacidad maxima de arreglos de trayectoria
            integer  :: n_pasos, k_cruce                                        !Numero de pasos e indice donde se cruza x_meta
            logical  :: alcanzo_meta, estado_ok                                 !Indicadores de exito de la integracion
            integer  :: idx_cruce                                               !Indice de cruce para iterar

            !! Se añade el atributo SAVE para forzar la asignación explicita y silenciar la advertencia de Gfortran !!
            real(dp), save :: t_arr(MAX_PASOS_CAL), x_arr(MAX_PASOS_CAL), v_arr(MAX_PASOS_CAL)        !Series t, x, v
            real(dp), save :: a_arr(MAX_PASOS_CAL), P_arr(MAX_PASOS_CAL), W_arr(MAX_PASOS_CAL)        !Series a, P, W'
            real(dp) :: t_meta, v_meta, W_meta                                  !Variables interpoladas en la meta

            !! Integra la trayectoria con RK4 fijando P0 y probando pcp_cand !!
            call integrar_trayectoria(m, Cd0, A, P0, pcp_cand, tauP, mu, w, theta, usar_fatiga, &
                                      x_meta, t_max, dt, 2, MAX_PASOS_CAL, &
                                      n_pasos, t_arr, x_arr, v_arr, a_arr, P_arr, W_arr, alcanzo_meta, estado_ok)

            !! Si no se alcanza la meta dentro de t_max o el estado es invalido !!
            if (.not. estado_ok .or. .not. alcanzo_meta .or. n_pasos < 2) then
                g_t = t_max - t_objetivo
                return
            end if

            !! Ubica el primer indice donde x_arr alcanza o supera x_meta !!
            k_cruce = n_pasos
            do idx_cruce = 2, n_pasos
                if (x_arr(idx_cruce) >= x_meta) then
                    k_cruce = idx_cruce
                    exit
                end if
            end do

            !! Interpola el instante exacto de llegada t_meta entre los pasos !!
            call instante_distancia(t_arr(k_cruce - 1), x_arr(k_cruce - 1), v_arr(k_cruce - 1), W_arr(k_cruce - 1), &
                                    t_arr(k_cruce), x_arr(k_cruce), v_arr(k_cruce), W_arr(k_cruce), &
                                    x_meta, t_meta, v_meta, W_meta)

            g_t = t_meta - t_objetivo
        end function residuo_pcp_local
    end subroutine calibrar_pcp_biseccion

end module modulo_dinamica
