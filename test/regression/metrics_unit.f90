program metrics_unit
  use nrtype
  use metrics
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
  implicit none
  real(wp) :: o(3),s(3),nan,inf
  integer :: failures=0, checks=0
  nan=ieee_value(0._wp,ieee_quiet_nan)
  inf=ieee_value(0._wp,ieee_positive_inf)
  o=[1._wp,2._wp,3._wp]; s=o
  call equal('perfect KGE',get_KGE(o,s,'1'),1._wp)
  call equal('perfect KGEP',get_KGEp(o,s,'1'),1._wp)
  call equal('two-point KGE',get_KGE(o(:2),s(:2),'1'),1._wp)
  call equal('perfect NSE',get_NSE(o,s,'1'),1._wp)
  call equal('perfect MAE',get_MAE(o,s,'1'),0._wp)
  call equal('perfect RMSE',get_RMSE(o,s,'1'),0._wp)
  s=[3._wp,2._wp,1._wp]
  call equal('reverse KGE',get_KGE(o,s,'1'),-1._wp)
  call equal('reverse NSE',get_NSE(o,s,'1'),-3._wp)
  call equal('reverse MAE',get_MAE(o,s,'1'),4._wp/3._wp)
  call equal('reverse RMSE',get_RMSE(o,s,'1'),sqrt(8._wp/3._wp))
  s=2._wp*o
  call equal('scaled KGE',get_KGE(o,s,'1'),1._wp-sqrt(2._wp))
  call equal('scaled KGEP',get_KGEp(o,s,'1'),0._wp)
  call equal('log MAE',get_MAE(o,s,'log'),sum(abs(log(o+0.02_wp)-log(s+0.02_wp)))/3._wp)
  call equal('boxcox RMSE',get_RMSE(o,s,'boxcox'),sqrt(sum((4._wp*(o**0.25_wp-s**0.25_wp))**2)/3._wp))
  call equal('negative exponent MAE',get_MAE(o,s,'-1'),sum(abs(1/(o+.02_wp)-1/(s+.02_wp)))/3._wp)
  call equal('sqrt RMSE',get_RMSE(o,s,'0.5'),sqrt(sum((sqrt(o)-sqrt(s))**2)/3._wp))
  call undefined('one-point KGE',get_KGE(o(:1),s(:1),'1'))
  call equal('one-point MAE',get_MAE(o(:1),s(:1),'1'),1._wp)
  call undefined('constant obs NSE',get_NSE([2._wp,2._wp,2._wp],s,'1'))
  call undefined('constant sim KGE',get_KGE(o,[2._wp,2._wp,2._wp],'1'))
  call undefined('NaN sim not dropped',get_MAE(o,[1._wp,nan,3._wp],'1'))
  call undefined('infinite sim',get_RMSE(o,[1._wp,inf,3._wp],'1'))
  call undefined('empty sample',get_MAE(o(:0),s(:0),'1'))
  call undefined('zero log offset',get_RMSE([0._wp,0._wp,0._wp],[0._wp,0._wp,0._wp],'log'))
  call undefined('invalid transform',get_RMSE(o,s,'garbage'))
  call undefined('trailing transform token',get_RMSE(o,s,'1 2'))
  call equal('zero-flow raw RMSE',get_RMSE([0._wp,0._wp,0._wp],[0._wp,0._wp,0._wp],'1'),0._wp)
  print '(a,i0,a,i0)', 'Checks: ',checks, ', failures: ',failures
  if (failures/=0) error stop 'metric unit checks failed'
contains
  subroutine equal(label,x,y)
    character(*) :: label
    real(wp) :: x,y
    checks=checks+1
    if (ieee_is_nan(x)) then
      failures=failures+1
      print *, 'FAIL ',label,': undefined'
    else if (abs(x-y)>1.e-12_wp*max(1._wp,abs(y))) then
      failures=failures+1
      print *, 'FAIL ',label,': ',x,' expected ',y
    else
      print *, 'PASS ',label
    endif
  end subroutine
  subroutine undefined(label,x)
    character(*) :: label
    real(wp) :: x
    checks=checks+1
    if (.not.ieee_is_nan(x)) then
      failures=failures+1
      print *, 'FAIL ',label,': ',x,' expected undefined'
    else
      print *, 'PASS ',label
    endif
  end subroutine
end program
