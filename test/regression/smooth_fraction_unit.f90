program smooth_fraction_unit
  use nrtype, only: wp
  use smoothers, only: smooth_fraction, evap_eps, smax, dsmax
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(wp), parameter :: widths(*)=[1.e-6_wp,evap_eps,1.e-2_wp,5.e-2_wp,1.e-1_wp]
  real(wp) :: z,e,f,dz,de,h,fd,previous,points(16),v,slope,width,scale
  integer :: i,j

  do i=1,size(widths)
    e=widths(i)
    width=sqrt(e)
    scale=smax(1._wp,0._wp,e)
    points=[0._wp,1.e-18_wp,1.e-15_wp,1.e-8_wp,.01_wp,.5_wp,1._wp-1.5_wp*width,1._wp-width,1._wp-.1_wp*width, &
      1._wp,1._wp+.1_wp*width,1._wp+width,1._wp+1.5_wp*width,2._wp,20._wp,1000._wp]
    previous=-1._wp
    do j=1,size(points)
      z=points(j)
      call smooth_fraction(z,e,f,dz,de)
      if(.not.all(ieee_is_finite([f,dz,de]))) error stop 'nonfinite evaporation fraction'
      if(f<0._wp.or.f>min(z,1._wp)) error stop 'evaporation fraction bounds'
      if(f<previous.or.dz<0._wp.or.de>1.e-12_wp) error stop 'evaporation fraction monotonicity'
      previous=f
      if(z==0._wp.and.(f/=0._wp.or.de/=0._wp)) error stop 'evaporation dry endpoint'
      if(z==1.e-18_wp) call check(f/z,1._wp/sqrt(1._wp+e),'dry limit',1.e-14_wp,1.e-12_wp)
      if(z==1._wp) call check(f,1._wp-0.5_wp*width/scale,'field capacity value',1.e-14_wp,1.e-12_wp)
      ! Compare to the KK operator used by potential melt in update_swe_diff.
      call check(f,1._wp-smax(1._wp-z,0._wp,e)/scale,'value',1.e-13_wp,1.e-12_wp)
      call check(dz,dsmax(1._wp-z,0._wp,e)/scale,'state slope',1.e-13_wp,1.e-9_wp)
      if(z==1000._wp.and.dz<=0._wp) error stop 'lost wet tail slope'
      call smooth_fraction(z,e,v,slope)
      if(v/=f.or.slope/=dz) error stop 'optional eps derivative changed primal or slope'
      ! Resolve the field-capacity transition; use an inward FD at dry storage.
      h=1.e-4_wp*max(width,min(abs(1._wp-z),1._wp))
      if(z<h) then
        fd=(-3._wp*f+4._wp*value(z+h,e)-value(z+2._wp*h,e))/(2._wp*h)
      else
        fd=(value(z+h,e)-value(z-h,e))/(2._wp*h)
      endif
      call check(dz,fd,'state derivative',2.e-6_wp,2.e-6_wp)
      h=1.e-4_wp*e
      fd=(value(z,e+h)-value(z,e-h))/(2._wp*h)
      call check(de,fd,'eps derivative',2.e-6_wp,2.e-6_wp)
    enddo
  enddo
  if(abs(value(1._wp,evap_eps)-0.999_wp)>2.e-9_wp) error stop 'production transition deficit'
  print *, 'PASS: KK smooth fraction values and partial derivatives, cases=',size(widths)*size(points)
contains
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
