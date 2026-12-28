program smooth_power_unit
  use nrtype, only: wp
  use smoothers, only: smooth_power
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(wp), parameter :: powers(*)=[.001_wp,.1_wp,.25_wp,.5_wp,1._wp,2._wp,2.127_wp,3._wp,5._wp,10._wp,20._wp]
  real(wp), parameter :: widths(*)=[1.e-6_wp,1.e-3_wp,1.e-2_wp]
  real(wp) :: x,p,e,f,dx,dp,h,fd,previous,points(10),v,slope,tau
  integer :: i,j,k

  do i=1,size(widths)
    e=widths(i)
    points=[0._wp,e/100._wp,e,3._wp*e,.1_wp,.5_wp,.99_wp,1._wp,1.2_wp,1000._wp]
    do j=1,size(powers)
      p=powers(j)
      previous=-1._wp
      do k=1,size(points)
        x=points(k)
        call smooth_power(x,p,e,f,dx,dp)
        if(.not.all(ieee_is_finite([f,dx,dp]))) error stop 'nonfinite power result'
        if(f<=previous.or.dx<=0._wp) error stop 'power monotonicity'
        previous=f
        if(x<=1._wp.and.(f<0._wp.or.f>1._wp)) error stop 'power bounds'
        if(x>1._wp.and.f<=1._wp) error stop 'unlimited groundwater clipped'
        if(p==1._wp.and.(f/=x.or.dx/=1._wp)) error stop 'linear identity'
        if(x==0._wp.or.x==1._wp) then
          if(f/=x.or.dp/=0._wp) error stop 'power endpoints'
        endif
        ! Independent log-sum-exp reference on the physical domain.
        tau=e/log(2._wp)
        call check(f,x*(logsumexp(x/tau)/logsumexp(1._wp/tau))**(p-1._wp),'value',1.e-12_wp)
        if(x==0._wp) call check(dx,(log(2._wp)/logsumexp(1._wp/tau))**(p-1._wp), &
          'dry slope',1.e-12_wp)
        ! Verify both the state-only and state-plus-parameter call paths.
        call smooth_power(x,p,e,v,slope)
        if(v/=f.or.slope/=dx) error stop 'optional derivative changed primal or slope'
        ! Scale increments to resolve the bend, including at the smallest width.
        h=1.e-6_wp*max(x,e)
        if(x==0._wp) then
          fd=(-3._wp*f+4._wp*value(h,p)-value(2._wp*h,p))/(2._wp*h)
        else if(x==1._wp) then
          fd=(3._wp*f-4._wp*value(x-h,p)+value(x-2._wp*h,p))/(2._wp*h)
        else
          fd=(value(x+h,p)-value(x-h,p))/(2._wp*h)
        endif
        call check(dx,fd,'state derivative',2.e-6_wp)
        h=1.e-5_wp
        fd=(value(x,p+h)-value(x,p-h))/(2._wp*h)
        call check(dp,fd,'exponent derivative',2.e-7_wp)
      enddo
    enddo
  enddo
  print *, 'PASS: smooth power values and partial derivatives, cases=',size(widths)*size(powers)*size(points)
contains
  ! Reference uses a scaled log-sum-exp instead of the production
  ! unscaled softplus calculation.
  real(wp) function logsumexp(z) result(v)
    real(wp), intent(in) :: z
    real(wp) :: m
    m=max(z,0._wp)
    v=m+log(exp(z-m)+exp(-m))
  end function

  function value(z,q) result(v)
    real(wp), intent(in) :: z,q
    real(wp) :: v,unused
    call smooth_power(z,q,e,v,unused)
  end function

  subroutine check(actual,expected,label,rtol)
    real(wp), intent(in) :: actual,expected,rtol
    character(*), intent(in) :: label
    if(.not.ieee_is_finite(expected).or.abs(actual-expected)>rtol*max(abs(actual),abs(expected))) then
      print *,label,' x,p,eps=',x,p,e,' actual,expected=',actual,expected
      error stop 1
    endif
  end subroutine
end program smooth_power_unit
