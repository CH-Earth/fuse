! Serial CVODES BDF integration with dense numerical Jacobians and quadrature.
! The caller owns the per-interval callback data for the duration of the call.
module cvodes_solver_module
  use, intrinsic :: iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use fsundials_core_mod
  use fnvector_serial_mod
  use fsunmatrix_dense_mod
  use fsunlinsol_dense_mod
  use fcvodes_mod
  implicit none
  private
  public :: integrate_cvodes, cvodes_rate

  type, public :: cvodes_work
    integer(c_long) :: steps=0, jac=0, errors=0, quad_errors=0, nonlinear_failures=0
  end type

  abstract interface
    integer(c_int) function cvodes_rate(t,y,rate,data) bind(C)
      import :: c_int, c_double, c_ptr, N_Vector
      real(c_double), value :: t
      type(N_Vector) :: y, rate
      type(c_ptr), value :: data
    end function
  end interface

contains

  ! Column i contains the endpoint and flux integrals for [edge(i),edge(i+1)].
  ! On failure discard ALL intervals and leave caller arrays unchanged.
  subroutine integrate_cvodes(rhs,quadrature,data,edge,y0,rtol,atol,qatol,states,amounts,flag,message,stats)
    type(cvodes_work), optional, intent(out) :: stats(:)
    procedure(cvodes_rate) :: rhs, quadrature
    type(c_ptr), intent(in) :: data(:)
    real(c_double), intent(in) :: edge(:), y0(:), rtol, atol, qatol
    real(c_double), intent(inout) :: states(:,:), amounts(:,:)
    integer(c_int), intent(out) :: flag
    character(*), intent(out) :: message
    type(c_ptr) :: ctx, mem
    type(N_Vector), pointer :: y, q
    type(SUNMatrix), pointer :: matrix
    type(SUNLinearSolver), pointer :: linear
    real(c_double), allocatable, target :: state(:), integral(:)
    real(c_double), allocatable :: endpoints(:,:), totals(:,:)
    integer(c_int64_t) :: n, nq
    integer :: count, i
    integer(c_int) :: rc

    n=size(y0,kind=c_int64_t)
    nq=size(amounts,1,kind=c_int64_t)
    count=size(data)
    flag=-1
    message='Invalid CVODES dimensions'
    if (present(stats)) then
      if (size(stats)/=count) return
    endif
    if (n<1.or.nq<1.or.count<1.or.size(edge)/=count+1) return
    if (size(states,1)/=n.or.size(states,2)/=count.or.size(amounts,2)/=count) return
    message='Invalid CVODES time, state or tolerance'
    if (.not.all(ieee_is_finite(edge)).or..not.all(ieee_is_finite(y0))) return
    if (.not.all(ieee_is_finite([rtol,atol,qatol]))) return
    if (any(edge(2:)<=edge(:count)).or.min(rtol,atol,qatol)<=0.d0) return

    ctx=c_null_ptr
    mem=c_null_ptr
    nullify(y,q,matrix,linear)
    allocate(state(n),integral(nq),endpoints(n,count),totals(nq,count))
    state=y0
    integral=0.d0
    flag=0
    message=''
    i=0
    call solve()

    ! Release resources in reverse dependency order on every exit path.
    if (c_associated(mem)) call FCVodeFree(mem)
    if (associated(linear)) then
      rc=FSUNLinSolFree(linear)
      if (rc/=0.and.flag==0) call fail('FSUNLinSolFree',rc)
    endif
    if (associated(matrix)) call FSUNMatDestroy(matrix)
    if (associated(q)) call FN_VDestroy(q)
    if (associated(y)) call FN_VDestroy(y)
    if (c_associated(ctx)) then
      rc=FSUNContext_Free(ctx)
      if (rc/=0.and.flag==0) call fail('FSUNContext_Free',rc)
    endif
    if (flag==0) then
      states=endpoints
      amounts=totals
    endif

  contains

    subroutine solve()
      real(c_double) :: reached(1), qtime(1)
      type(c_ptr) :: user
      integer(c_long) :: k(1)
      if (bad(FSUNContext_Create(SUN_COMM_NULL,ctx),'FSUNContext_Create')) return
      y=>FN_VMake_Serial(n,state,ctx)
      q=>FN_VMake_Serial(nq,integral,ctx)
      if (.not.associated(y).or..not.associated(q)) then
        call fail('FN_VMake_Serial',-1_c_int)
        return
      endif
      mem=FCVodeCreate(CV_BDF,ctx)
      if (.not.c_associated(mem)) then
        call fail('FCVodeCreate',-1_c_int)
        return
      endif
      if (bad(FCVodeInit(mem,c_funloc(rhs),edge(1),y),'FCVodeInit')) return
      if (bad(FCVodeSStolerances(mem,rtol,atol),'FCVodeSStolerances')) return
      matrix=>FSUNDenseMatrix(n,n,ctx)
      if (.not.associated(matrix)) then
        call fail('FSUNDenseMatrix',-1_c_int)
        return
      endif
      linear=>FSUNLinSol_Dense(y,matrix,ctx)
      if (.not.associated(linear)) then
        call fail('FSUNLinSol_Dense',-1_c_int)
        return
      endif
      if (bad(FCVodeSetLinearSolver(mem,linear,matrix),'FCVodeSetLinearSolver')) return
      if (bad(FCVodeQuadInit(mem,c_funloc(quadrature),q),'FCVodeQuadInit')) return
      if (bad(FCVodeQuadSStolerances(mem,rtol,qatol),'FCVodeQuadSStolerances')) return
      if (bad(FCVodeSetQuadErrCon(mem,1_c_int),'FCVodeSetQuadErrCon')) return
      do i=1,count
        ! Do not let multistep history or a quadrature carry across a forcing jump.
        user=data(i)
        if (bad(FCVodeSetUserData(mem,user),'FCVodeSetUserData')) return
        if (i>1) then
          integral=0.d0
          if (bad(FCVodeReInit(mem,edge(i),y),'FCVodeReInit')) return
          if (bad(FCVodeQuadReInit(mem,q),'FCVodeQuadReInit')) return
        endif
        if (bad(FCVodeSetStopTime(mem,edge(i+1)),'FCVodeSetStopTime')) return
        rc=FCVode(mem,edge(i+1),y,reached,CV_NORMAL)
        if (rc/=CV_SUCCESS.and.rc/=CV_TSTOP_RETURN) then
          call fail('FCVode',rc)
          return
        endif
        if (bad(FCVodeGetQuad(mem,qtime,q),'FCVodeGetQuad')) return
        if (reached(1)/=edge(i+1).or.qtime(1)/=reached(1).or. &
            .not.all(ieee_is_finite(state)).or..not.all(ieee_is_finite(integral))) then
          call fail('invalid CVODES endpoint',-1_c_int)
          return
        endif
        if (present(stats)) then
          if (bad(FCVodeGetNumSteps(mem,k),'FCVodeGetNumSteps')) return
          stats(i)%steps=k(1)
          if (bad(FCVodeGetNumJacEvals(mem,k),'FCVodeGetNumJacEvals')) return
          stats(i)%jac=k(1)
          if (bad(FCVodeGetNumErrTestFails(mem,k),'FCVodeGetNumErrTestFails')) return
          stats(i)%errors=k(1)
          if (bad(FCVodeGetQuadNumErrTestFails(mem,k),'FCVodeGetQuadNumErrTestFails')) return
          stats(i)%quad_errors=k(1)
          if (bad(FCVodeGetNumNonlinSolvConvFails(mem,k),'FCVodeGetNumNonlinSolvConvFails')) return
          stats(i)%nonlinear_failures=k(1)
        endif
        endpoints(:,i)=state
        totals(:,i)=integral
      enddo
    end subroutine

    logical function bad(code,operation)
      integer(c_int), intent(in) :: code
      character(*), intent(in) :: operation
      bad=code/=0
      if (bad) call fail(operation,code)
    end function

    subroutine fail(operation,code)
      integer(c_int), intent(in) :: code
      character(*), intent(in) :: operation
      character(180) :: detail
      flag=code
      write(detail,'(a,i0,a,i0)') trim(operation)//' returned ',code,' at interval ',i
      message=detail
    end subroutine
  end subroutine integrate_cvodes
end module cvodes_solver_module
