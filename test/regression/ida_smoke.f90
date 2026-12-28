! Independent of FUSE physics. Use unit reservoir time constant and integrate
! release as a second state, so each interval has an exact water balance.
module ida_reservoir
  use, intrinsic :: iso_c_binding
  use fsundials_core_mod
  implicit none
contains
  integer(c_int) function residual(t, y, yp, r, data) bind(C) result(status)
    real(c_double), value :: t
    type(N_Vector) :: y, yp, r
    type(c_ptr), value :: data
    real(c_double), pointer :: state(:), rate(:), res(:), inflow

    call c_f_pointer(data, inflow)
    state => FN_VGetArrayPointer(y)
    rate => FN_VGetArrayPointer(yp)
    res => FN_VGetArrayPointer(r)
    res(1) = rate(1) - (inflow - state(1))
    res(2) = rate(2) - state(1)
    status = 0
  end function residual
end module ida_reservoir

program ida_smoke
  use ida_reservoir
  use fida_mod
  use fnvector_serial_mod
  use fsunmatrix_dense_mod
  use fsunlinsol_dense_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer(c_int64_t), parameter :: n = 2
  real(c_double), parameter :: forcing(2) = [100.d0, 0.d0]
  real(c_double), target :: state(n), rate(n), inflow
  real(c_double) :: time, reached(1), storage, release, total
  type(c_ptr) :: ctx, mem
  type(N_Vector), pointer :: y, yp
  type(SUNMatrix), pointer :: matrix
  type(SUNLinearSolver), pointer :: solver
  integer(c_int) :: flag
  integer :: i

  call check(FSUNContext_Create(SUN_COMM_NULL, ctx), 'context')
  state = 0.d0
  rate = 0.d0
  y => FN_VMake_Serial(n, state, ctx)
  yp => FN_VMake_Serial(n, rate, ctx)
  if (.not.associated(y) .or. .not.associated(yp)) error stop 'serial vectors'
  mem = FIDACreate(ctx)
  if (.not.c_associated(mem)) error stop 'FIDACreate'
  matrix => FSUNDenseMatrix(n, n, ctx)
  if (.not.associated(matrix)) error stop 'dense matrix'
  solver => FSUNLinSol_Dense(y, matrix, ctx)
  if (.not.associated(solver)) error stop 'dense solver'

  storage = 0.d0
  total = 0.d0
  do i = 1, size(forcing)
    time = real(i-1, c_double)
    inflow = forcing(i)
    ! Preserve both states and replace the derivative at the forcing jump.
    rate = [inflow - state(1), state(1)]
    if (i == 1) then
      call check(FIDAInit(mem, c_funloc(residual), time, y, yp), 'init')
      call check(FIDASetUserData(mem, c_loc(inflow)), 'user data')
      call check(FIDASStolerances(mem, 1.d-10, 1.d-11), 'tolerances')
      call check(FIDASetLinearSolver(mem, solver, matrix), 'linear solver')
    else
      call check(FIDAReInit(mem, time, y, yp), 'reinit')
    end if
    call check(FIDASetStopTime(mem, time+1.d0), 'stop time')
    flag = FIDASolve(mem, time+1.d0, reached, y, yp, IDA_NORMAL)
    if (flag /= IDA_TSTOP_RETURN) call check(flag, 'solve')
    call verify(reached(1), time+1.d0, 1.d-12, 'time')
    storage = inflow + (storage-inflow)*exp(-1.d0)
    total = total + inflow
    release = total - storage
    call verify(state(1), storage, 1.d-6, 'storage')
    call verify(state(2), release, 1.d-6, 'cumulative release')
    call verify(sum(state), total, 1.d-8, 'water balance')
    print '(a,i0,2(a,f14.9))', 'interval ', i, ' storage=', state(1), ' release=', state(2)
  end do

  call FIDAFree(mem)
  call check(FSUNLinSolFree(solver), 'free solver')
  call FSUNMatDestroy(matrix)
  call FN_VDestroy(yp)
  call FN_VDestroy(y)
  call check(FSUNContext_Free(ctx), 'free context')
  print '(a)', 'PASS ida_smoke'
contains
  subroutine check(code, operation)
    integer(c_int), intent(in) :: code
    character(*), intent(in) :: operation
    if (code == 0) return
    print *, operation, ' returned ', code
    error stop 1
  end subroutine check

  subroutine verify(actual, expected, tolerance, name)
    real(c_double), intent(in) :: actual, expected, tolerance
    character(*), intent(in) :: name
    if (ieee_is_finite(actual) .and. abs(actual-expected) <= tolerance) return
    print *, name, ' actual=', actual, ' expected=', expected
    error stop 1
  end subroutine verify
end program ida_smoke
