! Build the map in FUSE working precision with the existing TOPMODEL quadrature.
program qbsat_rates
  use nrtype, only: wp
  use ieee_arithmetic
  use multiparam, only: mparam,dparam
  use model_defn, only: smodl
  use model_defnames, only: iopt_unlimpow_2, iopt_topmodel_q, iopt_direct_qbs
  implicit none
  integer :: i
  real(wp) :: original,ref
  if(storage_size(original)/=64) error stop 'Expected 64-bit FUSE working precision'
  open(10,file='topmodel.bin',access='stream',form='unformatted',status='old')
  open(11,file='qbsat.bin',access='stream',form='unformatted',status='new')
  open(12,file='qbsat_rates.csv',status='new')
  write(12,'(a)') 'parameter_set,MAXWATR_2,QB_POWR,BASERTE_topmodel,BASERTE_direct'
  smodl%iarch2=iopt_unlimpow_2
  do i=1,100
    read(10) mparam%maxwatr_2,original,mparam%loglamb,mparam%tishape,mparam%qb_powr
    smodl%iqbsat=iopt_topmodel_q
    mparam%baserte=original
    call mean_tipow()
    call qbsaturatn()
    ref=dparam%qbsat
    if(.not.ieee_is_finite(ref).or.ref<=0) error stop 'Invalid TOPMODEL rate'
    smodl%iqbsat=iopt_direct_qbs
    mparam%baserte=ref
    call qbsaturatn()
    if(dparam%qbsat/=ref) error stop 'Direct rate mismatch'
    write(11) ref
    write(12,'(i0,4(",",es25.17e3))') i,mparam%maxwatr_2,mparam%qb_powr,original,ref
  enddo
  close(10)
  close(11)
  close(12)
end program
