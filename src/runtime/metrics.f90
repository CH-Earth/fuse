module metrics
  use nrtype
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  implicit none
  private
  public :: get_KGE, get_KGEp, get_NSE, get_MAE, get_RMSE, get_metric
  public :: valid_metric, valid_transformation, invalid_metric, objective_version

  ! Version the modern scoring arithmetic independently of the physics mode.
  character(*), parameter :: objective_version = 'fuse-v2-standard-1'

contains

  logical function valid_metric(name)
    character(*), intent(in) :: name
    select case(name)
    case('KGE','KGEP','NSE','MAE','RMSE')
      valid_metric = .true.
    case default
      valid_metric = .false.
    end select
  end function

  real(wp) function invalid_metric()
    invalid_metric = ieee_value(0._wp, ieee_quiet_nan)
  end function

  ! Strictly parse one finite real exponent. In particular, list-directed
  ! input must not accept a trailing token, null field, or repetition count.
  logical function valid_transformation(transfo, exponent) result(valid)
    character(*), intent(in) :: transfo
    real(wp), intent(out), optional :: exponent
    character(:), allocatable :: s
    real(wp) :: p
    integer :: ios
    s = trim(adjustl(transfo))
    valid = .false.
    if (present(exponent)) exponent = 1._wp
    if (s == 'log' .or. s == 'boxcox') then
      valid = .true.
      return
    endif
    if (len(s) == 0) return
    if (verify(s,'0123456789.+-eEdD') /= 0) return
    read(s,*,iostat=ios) p
    if (ios /= 0) return
    if (.not.ieee_is_finite(p)) return
    valid = .true.
    if (present(exponent)) exponent = p
  end function

  ! Original streamflow transformations (not parameter transformations).
  ! The observation-dependent offset is fixed for a fixed observation mask.
  ! Do not silently fall back to the identity or drop invalid pairs.
  logical function transform_pair(obs, sim, transfo) result(valid)
    real(wp), intent(inout) :: obs(:), sim(:)
    character(*), intent(in) :: transfo
    real(wp) :: eps, p
    integer :: i
    valid = .false.
    if (.not.valid_transformation(transfo,p)) return
    if (transfo == 'log' .or. p < 0._wp) then
      eps = sum(obs)/(100._wp*size(obs))
      if (eps <= 0._wp) return
      obs = obs + eps
      sim = sim + eps
    endif
    select case(transfo)
    case('log')
      obs = log(obs)
      sim = log(sim)
    case('boxcox')
      obs = (obs**0.25_wp - 1._wp)/0.25_wp
      sim = (sim**0.25_wp - 1._wp)/0.25_wp
    case default
      if (p == 1._wp) then
        valid = .true.
        return
      endif
      do i=1,size(obs)
        if (.not.power_valid(obs(i),p)) return
        if (.not.power_valid(sim(i),p)) return
        obs(i) = obs(i)**p
        sim(i) = sim(i)**p
      enddo
    end select
    valid = all(ieee_is_finite(obs)) .and. all(ieee_is_finite(sim))
  end function

  logical function power_valid(x,p) result(valid)
    real(wp), intent(in) :: x,p
    real(wp) :: lx
    valid = .false.
    if (x == 0._wp) then
      valid = p >= 0._wp
      return
    endif
    lx = log(x)
    ! Only a positive log of the result can overflow. Avoid overflowing
    ! the product itself when an extreme exponent was supplied.
    if ((lx > 0._wp .and. p > 0._wp) .or. (lx < 0._wp .and. p < 0._wp)) then
      if (abs(lx) > 1._wp) then
        if (abs(p) > (log(huge(x))-1._wp)/abs(lx)) return
      else
        if (abs(p)*abs(lx) > log(huge(x))-1._wp) return
      endif
    endif
    valid = .true.
  end function

  ! Compute one score on an already fixed, paired observation sample.
  ! No missing simulated values are removed. Undefined scores are NaN;
  ! callers must explicitly check validity before passing to an optimizer.
  real(wp) function get_metric(name, obs, sim, transfo) result(score)
    character(*), intent(in) :: name
    real(wp), intent(in) :: obs(:), sim(:)
    character(*), intent(in), optional :: transfo
    real(wp), allocatable :: o(:), s(:), dobs(:), dsim(:)
    real(wp) :: mo, ms, so, ss, r, alpha, beta, cv_o, cv_s, bound, q
    integer :: n
    character(:), allocatable :: t

    score = invalid_metric()
    n = size(obs)
    if (n == 0 .or. size(sim) /= n) return
    if (.not.valid_metric(name)) return
    if (.not.all(ieee_is_finite(obs)) .or. .not.all(ieee_is_finite(sim))) return
    if (any(obs < 0._wp) .or. any(sim < 0._wp)) return
    ! Bound working magnitudes so sums of squared differences cannot
    ! overflow. Values outside this numerical range are invalid.
    bound = sqrt(huge(1._wp)/(16._wp*real(n,wp)))
    if (any(obs > bound) .or. any(sim > bound)) return
    o=obs; s=sim
    t='1'
    if (present(transfo)) t=trim(adjustl(transfo))
    if (.not.transform_pair(o,s,t)) return
    if (any(abs(o) > bound) .or. any(abs(s) > bound)) return

    select case(name)
    case('MAE')
      score = sum(abs(o-s))/n
    case('RMSE')
      score = sqrt(sum((o-s)**2)/n)
    case default
      if (n < 2) return
      mo = sum(o)/n
      dobs = o-mo
      so = sum(dobs**2)
      if (so <= 0._wp) return
      if (name == 'NSE') then
        if (.not.safe_ratio(sum((o-s)**2),so,q)) return
        score = 1._wp-q
        return
      endif
      ms = sum(s)/n
      dsim = s-ms
      ss = sum(dsim**2)
      if (ss <= 0._wp) return
      ! Pearson correlation: use the SAME normalization for covariance
      ! and variances. The previous code multiplied Pearson by (n-1)/n.
      if (.not.safe_ratio(sum(dobs*dsim),sqrt(so)*sqrt(ss),r)) return
      r = max(-1._wp,min(1._wp,r))
      if (.not.safe_ratio(ms,mo,beta)) return
      if (name == 'KGE') then
        if (.not.safe_ratio(sqrt(ss),sqrt(so),alpha)) return
      else
        if (.not.safe_ratio(sqrt(ss/real(n-1,wp)),ms,cv_s)) return
        if (.not.safe_ratio(sqrt(so/real(n-1,wp)),mo,cv_o)) return
        if (.not.safe_ratio(cv_s,cv_o,alpha)) return
      endif
      if (all(o==s)) then
        score = 1._wp
      else
        if (max(abs(alpha),abs(beta)) > huge(score)/2._wp) return
        score = 1._wp-norm2([r-1._wp,alpha-1._wp,beta-1._wp])
      endif
    end select
    if (.not.ieee_is_finite(score)) score = invalid_metric()
  end function

  logical function safe_ratio(a,b,q) result(valid)
    real(wp), intent(in) :: a,b
    real(wp), intent(out) :: q
    valid = .false.
    q=invalid_metric()
    if (.not.ieee_is_finite(a) .or. .not.ieee_is_finite(b)) return
    if (b == 0._wp) return
    if (abs(b) < 1._wp) then
      if (abs(a) > huge(a)*abs(b)) return
    endif
    q=a/b
    valid=ieee_is_finite(q)
  end function

  ! Keep the established public metric entry points and optional transform.
  real(wp) function get_KGE(obs,sim,transfo)
    real(wp), intent(in) :: obs(:),sim(:)
    character(*), intent(in), optional :: transfo
    get_KGE=get_metric('KGE',obs,sim,transfo)
  end function

  real(wp) function get_KGEp(obs,sim,transfo)
    real(wp), intent(in) :: obs(:),sim(:)
    character(*), intent(in), optional :: transfo
    get_KGEp=get_metric('KGEP',obs,sim,transfo)
  end function

  real(wp) function get_NSE(obs,sim,transfo)
    real(wp), intent(in) :: obs(:),sim(:)
    character(*), intent(in), optional :: transfo
    get_NSE=get_metric('NSE',obs,sim,transfo)
  end function

  real(wp) function get_MAE(obs,sim,transfo)
    real(wp), intent(in) :: obs(:),sim(:)
    character(*), intent(in), optional :: transfo
    get_MAE=get_metric('MAE',obs,sim,transfo)
  end function

  real(wp) function get_RMSE(obs,sim,transfo)
    real(wp), intent(in) :: obs(:),sim(:)
    character(*), intent(in), optional :: transfo
    get_RMSE=get_metric('RMSE',obs,sim,transfo)
  end function
end module metrics
