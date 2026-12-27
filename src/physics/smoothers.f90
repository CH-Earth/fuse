module smoothers
  use nrtype, only: wp

  implicit none

  private
  ! Dimensionless trial width for the differentiable two-store configuration.
  real(wp), parameter, public :: power_eps = 1.e-6_wp
  ! Dimensionless trial width for upper-layer evaporation.
  real(wp), parameter, public :: evap_eps = 1.e-3_wp
  public :: smooth_power, smooth_fraction
  public:: sigmoid,dsigmoid
  public:: LOGISMOOTH
  public:: smoother
  public:: smax,dsmax
  public:: smin,dsmin
  public:: sfrac,dsfrac
  public:: sclamp,dsclamp

contains

  ! Factorized softplus power for x >= 0, p > 0, eps > 0.
  ! eps is the unnormalized softplus value at zero (tau*log(2)).
  ! No upper clamp: groundwater may exceed its reference scale.
  ! Solver trial inputs must respect the physical nonnegative domain.
  ! dfdp is the direct exponent partial at fixed x and eps.
  pure elemental subroutine smooth_power(x, p, eps, f, dfdx, dfdp)
    use nrtype, only: wp
    implicit none
    real(wp), intent(in) :: x, p, eps
    real(wp), intent(out) :: f, dfdx
    real(wp), intent(out), optional :: dfdp
    real(wp) :: tau, q, s, s1, ratio, factor, elasticity

    tau = eps/log(2._wp)
    ! Stable softplus on the physical domain: avoid exp(x/tau).
    q = exp(-x/tau)
    s = x + tau*log(1._wp + q)
    s1 = 1._wp + tau*log(1._wp + exp(-1._wp/tau))
    ratio = s/s1
    factor = ratio**(p - 1._wp)
    f = x*factor
    ! x*s'(x)/s(x), bounded in [0,1] on the physical domain.
    elasticity = (x/s)/(1._wp + q)
    dfdx = factor*(1._wp + (p - 1._wp)*elasticity)
    if (present(dfdp)) dfdp = f*log(ratio)
  end subroutine smooth_power

  ! Normalized softplus approximation of min(z,1), z >= 0, eps > 0:
  ! f = 1 - softplus(1-z)/softplus(1), tau = eps/log(2).
  ! f(0)=0, 0 <= f <= min(z,1), f approaches 1 as z increases.
  ! eps is the unnormalized softplus value at zero, as in smooth_power.
  ! min/abs below are stable log-sum-exp identities, not flux clamps.
  ! dfdz and optional dfdeps are partials at fixed eps and z, respectively.
  pure elemental subroutine smooth_fraction(z, eps, f, dfdz, dfdeps)
    real(wp), intent(in) :: z, eps
    real(wp), intent(out) :: f, dfdz
    real(wp), intent(out), optional :: dfdeps
    real(wp) :: tau, d, q, q0, l, l0, s1, ds1_dtau, ds_dtau

    tau = eps/log(2._wp)
    d = 1._wp - z
    q = exp(-abs(d)/tau)
    q0 = exp(-1._wp/tau)
    l = log(1._wp + q)
    l0 = log(1._wp + q0)
    s1 = 1._wp + tau*l0
    ! Evaluate the softplus difference directly to avoid losing dry storage
    ! to cancellation in 1 - softplus(1-z)/softplus(1).
    f = (min(z,1._wp) + tau*(l0-l))/s1
    dfdz = exp(min(d,0._wp)/tau)/((1._wp + q)*s1)
    if (present(dfdeps)) then
      ds1_dtau = l0 + (1._wp/tau)*(q0/(1._wp + q0))
      ds_dtau = l + (abs(d)/tau)*(q/(1._wp + q))
      dfdeps = ((1._wp-f)*ds1_dtau - ds_dtau)/(s1*log(2._wp))
    endif
  end subroutine smooth_fraction

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  PURE FUNCTION sfrac(x,xmax,ms) result(xf)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Use smoothed min function to compute smooth fraction
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  implicit none
  real(wp),   intent(in)                 :: x           ! x value
  real(wp),   intent(in)                 :: xmax        ! maximum value
  real(wp),   intent(in)                 :: ms          ! smoothing parameter
  real(wp)                               :: xp          ! smooth min(x,xmax)
  real(wp)                               :: xf          ! smooth fraction x/xmax
  xp = xmax - smax(xmax - x, 0._wp, ms)   ! smooth version of min(x, xmax)
  xf = max(0._wp, xp) / xmax              ! use max(0._wp, xp) to account for small neg values at zero
  end function sfrac

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  PURE FUNCTION dsfrac(x,xmax,ms) result(dxf_dx)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Get derivative of the smooth fraction
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  implicit none
  real(wp),   intent(in)                 :: x           ! x value
  real(wp),   intent(in)                 :: xmax        ! maximum value
  real(wp),   intent(in)                 :: ms          ! smoothing parameter
  real(wp)                               :: dxp_dx      ! derivative of the max smoother
  real(wp)                               :: dxf_dx      ! derivative of the smoothed fraction
  ! NOTE: ignore the hard clamp at zero (very small differences and not worth the extra expense)
  dxp_dx = dsmax(xmax - x, 0._wp, ms)  ! note signs cancel out
  dxf_dx = dxp_dx / xmax
  end function dsfrac

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  PURE FUNCTION smax(x,xmin,ms) result(xp)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Compute smoothed max function following Kavetski and Kuczera (2007)
  !
  ! Kavetski, D. and Kuczera, G., 2007. Model smoothing strategies to remove microscale
  ! discontinuities and spurious secondary optima in objective functions in hydrological
  ! calibration. Water Resources Research, 43(3).
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  implicit none
  real(wp),   intent(in)                 :: x           ! x value
  real(wp),   intent(in)                 :: xmin        ! minimum value
  real(wp),   intent(in)                 :: ms          ! smoothing parameter
  real(wp)                               :: srt         ! sqrt(x*x + ms)
  real(wp)                               :: xp          ! smooth max(x,xmin)
  srt = sqrt((x-xmin)**2 + ms)
  xp  = 0.5_wp*(x + xmin + srt)              ! smooth max(x,xmin)
  end function smax

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  PURE FUNCTION dsmax(x,xmin,ms) result(dxp)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Compute derivative of smoothed max function of Kavetski and Kuczera (2007)
  !
  ! Kavetski, D. and Kuczera, G., 2007. Model smoothing strategies to remove microscale
  ! discontinuities and spurious secondary optima in objective functions in hydrological
  ! calibration. Water Resources Research, 43(3).
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  implicit none
  real(wp),   intent(in)                 :: x           ! x value
  real(wp),   intent(in)                 :: xmin        ! minimum value
  real(wp),   intent(in)                 :: ms          ! smoothing parameter
  real(wp)                               :: u           ! x-xmin
  real(wp)                               :: srt         ! sqrt(x*x + ms)
  real(wp)                               :: dxp         ! derivative of smooth max(x,xmin)
  u   = x-xmin
  srt = sqrt(u*u + ms)
  dxp = 0.5_wp*(1._wp + u/srt)              ! derivative of smooth max(x,xmin)
  end function dsmax

  ! ---------------------------------------------------------------------------------------
  ! Extra helper functions
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! compute smin, sclamp, and derivatives
  ! ---------------------------------------------------------------------------------------

  pure function smin(x, xmax, ms) result(xp)
    use nrtype
    implicit none
    real(wp), intent(in) :: x, xmax, ms
    real(wp) :: xp
    xp = xmax - smax(xmax - x, 0._wp, ms)
  end function smin
  
  pure function dsmin(x, xmax, ms) result(dxp)
    use nrtype
    implicit none
    real(wp), intent(in) :: x, xmax, ms
    real(wp) :: dxp
    dxp = dsmax(xmax - x, 0._wp, ms)
  end function dsmin
  
  pure function sclamp(x, xmin, xmax, ms) result(xp)
    use nrtype
    implicit none
    real(wp), intent(in) :: x, xmin, xmax, ms
    real(wp) :: xp
    xp = smax( smin(x, xmax, ms), xmin, ms )
  end function sclamp
  
  pure function dsclamp(x, xmin, xmax, ms) result(dxp)
    use nrtype
    implicit none
    real(wp), intent(in) :: x, xmin, xmax, ms
    real(wp) :: v
    real(wp) :: dxp
    v   = smin(x, xmax, ms)
    dxp = dsmax(v, xmin, ms) * dsmin(x, xmax, ms)
  end function dsclamp


  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------
 
  pure real(wp) function sigmoid(z, beta) result(s)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! A simple sigmoid smoother centered on zero
  ! ---------------------------------------------------------------------------------------
  use nrtype
  implicit none
  real(wp), intent(in) :: z, beta
  real(wp) :: zb

  zb = z/beta

  if (zb >= 0._wp) then
    s = 1._wp / (1._wp + exp(-zb))
  else
    s = exp(zb) / (1._wp + exp(zb))
  end if

  end function sigmoid

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  pure real(wp) function dsigmoid(s, beta) result(ds_dz)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Derivative in the sigmoid w.r.t. z given already have the sigmoid
  ! ---------------------------------------------------------------------------------------  
  use nrtype
  implicit none
  real(wp), intent(in) :: s, beta
  ds_dz = (s/beta) * (1._wp - s)
  end function dsigmoid

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------


  PURE FUNCTION smoother(STATE,STATE_MAX,PSMOOTH) result(w_func)
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Provides the option of different smoothers
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  IMPLICIT NONE
  REAL(WP), INTENT(IN)                   :: STATE       ! model state
  REAL(WP), INTENT(IN)                   :: STATE_MAX   ! maximum model state
  REAL(WP), INTENT(IN)                   :: PSMOOTH     ! smoothing parameter (fraction of state)
  real(wp)                               :: w_func      ! smoothed threshold
  real(wp)                               :: delta       ! scale factor

  ! logistic smoothing (original)
  w_func = LOGISMOOTH(STATE,STATE_MAX,PSMOOTH)

  ! qintic smoother (plays better with Newton)
  !delta  = MAX(PSMOOTH*STATE_MAX, 1.0e-6_WP*STATE_MAX)
  !w_func = SMOOTHSTEP5_W(STATE,STATE_MAX,delta)

  end function smoother

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  PURE FUNCTION LOGISMOOTH(STATE,STATE_MAX,PSMOOTH)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Uses a logistic function to smooth the threshold at the top of a bucket
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  IMPLICIT NONE
  REAL(WP), INTENT(IN)                   :: STATE       ! model state
  REAL(WP), INTENT(IN)                   :: STATE_MAX   ! maximum model state
  REAL(WP), INTENT(IN)                   :: PSMOOTH     ! smoothing parameter (fraction of state)
  real(wp)                               :: arg         ! clamp argument
  REAL(WP)                               :: ASMOOTH     ! actual smoothing
  REAL(WP)                               :: LOGISMOOTH  ! FUNCTION name
  ! ---------------------------------------------------------------------------------------
  ASMOOTH = PSMOOTH*STATE_MAX                           ! actual smoothing
  arg     = -(STATE - (STATE_MAX - 5*ASMOOTH))/ASMOOTH  ! argument
  !arg     = max(min(arg, 50._WP), -50._WP)              ! clamp
  LOGISMOOTH = 1._WP / ( 1._WP + EXP(arg) )
  ! ---------------------------------------------------------------------------------------
  END FUNCTION LOGISMOOTH

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------
  
  PURE FUNCTION SMOOTHSTEP5_W(STATE, STATE_MAX, DELTA) RESULT(W)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2025
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Uses a qintic function to smooth the threshold at the top of a bucket
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  IMPLICIT NONE
  REAL(WP), INTENT(IN) :: STATE, STATE_MAX, DELTA
  REAL(WP) :: W, x

  x = (STATE - (STATE_MAX - DELTA)) / DELTA
  IF (x <= 0._WP) THEN
     W = 0._WP
  ELSEIF (x >= 1._WP) THEN
     W = 1._WP
  ELSE
     W = x*x*x*(10._WP + x*(-15._WP + 6._WP*x))
  END IF
  END FUNCTION

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------
  
  PURE FUNCTION SMOOTHSTEP5_DWDS(STATE, STATE_MAX, DELTA) RESULT(DWDS)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2025
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Compute the derivative of the qintic function
  ! ---------------------------------------------------------------------------------------
  USE nrtype
  IMPLICIT NONE
  REAL(WP), INTENT(IN) :: STATE, STATE_MAX, DELTA
  REAL(WP) :: DWDS, x

  IF (DELTA <= 0._WP) THEN
     DWDS = 0._WP
     RETURN
  END IF

  x = (STATE - (STATE_MAX - DELTA)) / DELTA
  IF (x <= 0._WP .OR. x >= 1._WP) THEN
     DWDS = 0._WP
  ELSE
     DWDS = (30._WP * x*x * (1._WP - x)*(1._WP - x)) / DELTA
  END IF
  END FUNCTION

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

end module smoothers
