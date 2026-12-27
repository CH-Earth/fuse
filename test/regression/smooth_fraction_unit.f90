program smooth_fraction_unit
  use nrtype, only: wp
  use smoothers, only: smooth_fraction, evap_eps
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(wp), parameter :: widths(*)=[1.e-6_wp,evap_eps,1.e-2_wp,5.e-2_wp,1.e-1_wp]
  real(wp) :: z,e,f,dz,de,h,fd,previous,points(15),v,slope,tau,l,l0
  integer :: i,j

  do i=1,size(widths)
    e=widths(i)
    tau=e/log(2._wp)
    l0=logsumexp(1._wp/tau)
    points=[0._wp,1.e-15_wp,1.e-8_wp,.01_wp,.5_wp,1._wp-3*e,1._wp-e,1._wp-.1_wp*e, &
      1._wp,1._wp+.1_wp*e,1._wp+e,1._wp+3*e,2._wp,20._wp,1000._wp]
    previous=-1._wp
    do j=1,size(points)
      z=points(j)
      call smooth_fraction(z,e,f,dz,de)
      if(.not.all(ieee_is_finite([f,dz,de]))) error stop 'nonfinite evaporation fraction'
      if(f<0._wp.or.f>min(z,1._wp)) error stop 'evaporation fraction bounds'
      if(f<previous.or.dz<0._wp.or.de>1.e-12_wp) error stop 'evaporation fraction monotonicity'
      previous=f
      if(z==0._wp.and.(f/=0._wp.or.de/=0._wp)) error stop 'evaporation dry endpoint'
      if(z==1._wp) call check(f,1._wp-log(2._wp)/l0,'field capacity value',1.e-14_wp,1.e-12_wp)
      ! Independent scaled log-sum-exp reference for both primal and slope.
      l=logsumexp((1._wp-z)/tau)
      call check(f,1._wp-l/l0,'value',2.e-15_wp,1.e-12_wp)
      call check(dz,exp((1._wp-z)/tau-l)/(tau*l0),'state slope',1.e-13_wp,1.e-9_wp)
      call smooth_fraction(z,e,v,slope)
      if(v/=f.or.slope/=dz) error stop 'optional width derivative changed primal or slope'
      ! Resolve the field-capacity transition; use an inward FD at dry storage.
      h=1.e-4_wp*max(e,min(abs(1._wp-z),1._wp))
      if(z<h) then
        fd=(-3._wp*f+4._wp*value(z+h,e)-value(z+2._wp*h,e))/(2._wp*h)
      else
        fd=(value(z+h,e)-value(z-h,e))/(2._wp*h)
      endif
      call check(dz,fd,'state derivative',2.e-6_wp,2.e-6_wp)
      h=1.e-4_wp*e
      fd=(value(z,e+h)-value(z,e-h))/(2._wp*h)
      call check(de,fd,'width derivative',2.e-6_wp,2.e-6_wp)
    enddo
  enddo
  print *, 'PASS: smooth fraction values and partial derivatives, cases=',size(widths)*size(points)
contains
  real(wp) function logsumexp(a) result(v)
    real(wp), intent(in) :: a
    real(wp) :: m
    m=max(a,0._wp)
    v=m+log(exp(a-m)+exp(-m))
  end function

  real(wp) function value(x,w) result(v)
    real(wp), intent(in) :: x,w
    real(wp) :: unused
    call smooth_fraction(x,w,v,unused)
  end function

  subroutine check(actual,expected,label,atol,rtol)
    real(wp), intent(in) :: actual,expected,atol,rtol
    character(*), intent(in) :: label
    if(.not.ieee_is_finite(expected).or.abs(actual-expected)>atol+rtol*max(abs(actual),abs(expected))) then
      print *,label,' z,eps=',z,e,' actual,expected=',actual,expected
      error stop 1
    endif
  end subroutine
end program smooth_fraction_unit
