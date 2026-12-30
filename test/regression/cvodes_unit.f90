! Manufactured systems only. No FUSE process equations or global state.
module cvodes_test_callbacks
  use, intrinsic :: iso_c_binding
  use fsundials_core_mod
  implicit none
  type, bind(C) :: forcing
    integer(c_int) :: problem
    real(c_double) :: input
  end type
contains
  integer(c_int) function rates(t,y,ydot,data) bind(C) result(status)
    real(c_double), value :: t
    type(N_Vector) :: y, ydot
    type(c_ptr), value :: data
    type(forcing), pointer :: f
    real(c_double), pointer :: x(:), dx(:)
    call c_f_pointer(data,f)
    x=>FN_VGetArrayPointer(y)
    dx=>FN_VGetArrayPointer(ydot)
    status=0
    select case(f%problem)
    case(1)
      dx(1)=f%input-x(1)
    case(2)
      dx(1)=x(2)-1.5d0*x(1)
      dx(2)=x(1)-1.5d0*x(2)
    case(3)
      dx(1)=-x(1)*(1.d0+x(2))
      dx(2)=-dx(1)
    case default
      status=-1
    end select
  end function

  integer(c_int) function fluxes(t,y,qdot,data) bind(C) result(status)
    real(c_double), value :: t
    type(N_Vector) :: y, qdot
    type(c_ptr), value :: data
    type(forcing), pointer :: f
    real(c_double), pointer :: x(:), q(:)
    call c_f_pointer(data,f)
    x=>FN_VGetArrayPointer(y)
    q=>FN_VGetArrayPointer(qdot)
    status=0
    select case(f%problem)
    case(1)
      q(1)=f%input
      q(2)=x(1)
    case(2)
      q(1)=.5d0*(x(1)+x(2))
    case(3)
      q(1)=x(1)*(1.d0+x(2))
    case default
      status=-1
    end select
  end function
end module

program cvodes_unit
  use cvodes_test_callbacks
  use cvodes_solver_module, only: integrate_cvodes
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(forcing), target :: f(2)
  type(c_ptr) :: handles(2)
  real(c_double) :: y(1,2), amount(2,2), pair(2,1), total(1,1), s, d, u
  real(c_double), parameter :: rel=1.d-10, abs_tol=1.d-12
  integer(c_int) :: flag
  integer :: i
  character(200) :: msg

  handles=[c_loc(f(1)),c_loc(f(2))]
  f=[forcing(1,100.d0),forcing(1,0.d0)]
  y=-7.d0
  amount=-8.d0
  call reservoir([0.d0,1.d0,1.d0])
  if (flag==0.or.any(y/=-7.d0).or.any(amount/=-8.d0)) error stop 'invalid interval accepted'

  ! An unrecoverable callback after one successful interval must not publish
  ! partial output. SUNDIALS emits an expected error diagnostic here.
  f(2)%problem=-1
  call reservoir([0.d0,1.d0,1.25d0])
  if (flag>=0.or.index(msg,'interval 2')==0.or.any(y/=-7.d0).or.any(amount/=-8.d0)) &
    error stop 'failed interval published results'
  f(2)%problem=1
  do i=1,20
    call reservoir([0.d0,1.d0,1.25d0])
    call success()
    s=100.d0*(1.d0-exp(-1.d0))
    call close_to(y(1,1),s,'wet storage')
    call close_to(y(1,2),s*exp(-.25d0),'dry storage')
    call close_to(amount(1,1),100.d0,'input integral')
    call close_to(amount(1,2),0.d0,'reset input integral')
    call close_to(amount(2,1),100.d0-s,'wet release')
    call close_to(amount(2,2),s*(1.d0-exp(-.25d0)),'dry release')
    call close_to(y(1,2)+sum(amount(2,:)),100.d0,'combined balance')
  enddo
  print *, 'PASS: forcing jump, quadrature reset, failure recovery and 20 create/free cycles'

  f(1)%problem=2
  call coupled()
  s=exp(-.5d0)
  d=exp(-2.5d0)
  call close_to(pair(1,1),.5d0*(s+d),'linear upper')
  call close_to(pair(2,1),.5d0*(s-d),'linear lower')
  call close_to(total(1,1),1.d0-s,'combined outlet')
  print *, 'PASS: coupled linear reservoirs and outlet integral'

  ! U+L=1 gives dU/dt = -U(2-U) for the nonlinear exchange law.
  f(1)%problem=3
  call coupled()
  u=2.d0/(1.d0+exp(2.d0))
  call close_to(pair(1,1),u,'nonlinear upper')
  call close_to(pair(2,1),1.d0-u,'nonlinear lower')
  call close_to(total(1,1),1.d0-u,'nonlinear transfer')
  print *, 'PASS: nonlinear feedback and transfer integral'
contains
  subroutine reservoir(times)
    real(c_double), intent(in) :: times(3)
    call integrate_cvodes(rates,fluxes,handles,times,[0.d0],rel,abs_tol,abs_tol,y,amount,flag,msg)
  end subroutine
  subroutine coupled()
    call integrate_cvodes(rates,fluxes,handles(:1),[0.d0,1.d0],[1.d0,0.d0],rel,abs_tol,abs_tol,pair,total,flag,msg)
    call success()
  end subroutine
  subroutine success()
    if (flag/=0) then
      print *,trim(msg)
      error stop 'CVODES integration failed'
    endif
  end subroutine
  subroutine close_to(actual,expected,label)
    real(c_double), intent(in) :: actual,expected
    character(*), intent(in) :: label
    if (ieee_is_finite(actual).and.abs(actual-expected)<2.d-8*max(1.d0,abs(expected))) return
    print *,label,actual,expected
    error stop 'analytical comparison failed'
  end subroutine
end program
