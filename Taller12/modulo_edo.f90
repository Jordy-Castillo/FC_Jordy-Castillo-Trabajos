
module edo
  implicit none
  real(8), parameter :: g = 9.81_8                                              !aceleracion de la gravedad (m/s^2)
  real(8), parameter :: vt = 50.0_8                                             !velocidad terminal (m/s)

contains

  function f(t,v) result(pendiente)
    real(8), intent(in) :: t, v                                                 !tiempo (s) y velocidad inicial (m/s)
    real(8)             :: pendiente                                            !tasa de cambio de la velocidad (m/s^2)
    pendiente = g*(1.0_8 - (v**2 / vt**2))                                      !Tasa de cambio de la velocidad
  end function f                                                                !el (t) no se usa en el calculo, pero se exige incluirlo


  function paso(metodo,t,v,h) result(v_nuevo)
    integer, intent(in) :: metodo                                               !Metodo de integracion
    real(8), intent(in) :: t, v, h                                              !tiempo (s), velocidad (m/s) y paso (s)
    real(8)             :: v_nuevo                                              !Velocidad en el paso h
    real(8)             :: k1, k2, k3, k4                                       !pendientes intermedias para los metodos

    select case (metodo)                                                        !seleccionar el metodo

!!! METODO DE EULER DE ORDEN 1 CON REGLA DE RECTANGULO !!!
    case (1)
      v_nuevo = v + h*f(t,v)                                                    !Usa la pendiente del inicio como si fuera constante durante h

!!! METODO DE RUNGE-KUTTA DE ORDEN 2 CON REGLA DE PUNTO MEDIO !!!
    case (2)
      k1 = f(t,v)                                                               !pendiente en (t, v); sirve para estimar v en el punto medio
      k2 = f( t + h/2.0_8, v + (h/2.0_8)*k1 )
      v_nuevo = v + h*k2                                                        !medir el paso completo usando la anterior pendiente

!!! METODO DE RUNGE-KUTTA DE ORDEN 4 CON REGLA DE SIMPSON !!!
    case (3)
      k1 = f(t,v)                                                               !pendiente del inicio
      k2 = f( t + h/2.0_8, v + (h/2.0_8)*k1 )
      k3 = f( t + h/2.0_8, v + (h/2.0_8)*k2 )
      k4 = f( t + h, v + h*k3)
      v_nuevo = v + (h/6.0_8) * (k1 + 2.0_8*k2 + 2.0_8*k3 + k4)                 !los dos puntos medios pesan doble (como Simpson)

    case default
      v_nuevo = v                                                               !se devuelve v sin cambios porque el enunciado prohibe stop
    end select                                                                  !caso de error, si no aplica ninguno anterior
  end function paso


  subroutine resolver(metodo, h, n, v0, t_arr, v_arr)                           !subroutine para resolver ecuacion diferencial
    integer, intent(in) :: metodo, n                                            !metodo y numero de pasos
    real(8), intent(in) :: h, v0                                                !tamaño de pasos y velocidad inicial
    real(8), intent(out) :: t_arr(0:n), v_arr(0:n)                              !Arreglos de salida de 0 a n (n+1 elementos)
    integer :: i                                                                !contador arbitrario
    real(8) :: t_actual, v_actual                                               !variables escalares a usar

    !! condiciones iniciales en el momento i=0 !!
    t_actual = 0.0_8                                                            !# iniciar el tiempo en 0 y la   #
    v_actual = v0                                                               !# velocidad en v0, para poder   #
    t_arr(0) = t_actual                                                         !# guardar el estado inicial en  #
    v_arr(0) = v_actual                                                         !# la posicion y arreglos en 0   #

    !! Un bucle para calcular los pasos !!
    do i=1, n                                                             !primero se avanza v con el t del inicio del paso.....
      v_actual = paso(metodo, t_actual, v_actual, h)                      !...si t se actualizara antes, f se evaluaria en el instante equivocado
      t_actual = t_actual + h                                                   !avanzar el tiempo en paso h
      t_arr(i) = t_actual                                                       !almacenar el nuevo instante
      v_arr(i) = v_actual                                                       !almacenar la nueva velocidad en los arreglos
    end do
  end subroutine resolver

end module edo
