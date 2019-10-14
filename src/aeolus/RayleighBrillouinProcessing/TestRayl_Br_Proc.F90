program Test_Rayl_Br_Proc
  !  #[ documentation
  !
  ! This program estimates the wind velocity according to the values
  ! of pressures Pmod, temperatures Tmod, measured Rayleigh channel
  ! responses RRmes, and scattering ratios rho.
  !
  !
  ! SUBROUTINES CALLED: 1
  ! subroutine Rayl_Brill_Proc()
  !
  ! History
  !     13-Jun-2005  Paul Poli METEO FRANCE   Original code
  !     28-Sep-2005  Paul Poli    Added dwind/dT, dwind/dP
  !     04-Nov-2005  J. de Kloe   simplified by adding all subroutines together
  !                               in a single module named TentiSpectrum
  !     09-Nov-2005  J. de Kloe   simplified the interface
  !     23-Dec-2005  D. Tan       Add dwind/dR
  !     30-Jul-2007  P. Poli Make RBC dataflow explicit
  !     18-Oct-2007  J. de Kloe   added a nullify statement
  !     19-Dec-2007  P. Poli      added a nullify statement
  !     16-Jan-2008  J. de Kloe   phase out integer kind i_
  !     12-Mar-2008  J. de Kloe   adapt to changed interface of DirectBinaryIO
  !     28-Sep-2009  D. Tan       Reference pulse processing
  !     27-Feb-2014  J. de Kloe   adapt to changes in DirectBinary module
  !     08-Feb-2014  J. de Kloe   remove an unused variable
  !     10-Apr-2014  M. Rennie    df/dR_int_ref included
  !     06-Feb-2015  M. Rennie    add freq_to_wind_fac
  !     30-Sep-2016  M. Rennie    Allow control of RB Mie correction via AUX_PAR
  !     10-May-2017  J. de Kloe   load RBC file here in stead of in the
  !                               subroutine Rayl_Brill_Proc
  !
  !  #]
  !  #[ modules used
  USE RBC_DataStructure, only: RBC_DataType
  USE RayleighBrillouinProcessing, only: Rayl_Brill_Proc,&
       Load_Rayl_Brill_Tables, Unload_Rayl_Brill_Tables

  USE Numerics,      only: r8_ ! ,missing_indicator_real_r8
  USE ErrorHandler,  only: no_error
  USE Logging, only: program_abort
  USE AeolusConstants, only: lambda
  !  #]
  !  #[ variables
  implicit none

  ! variables needed to test the subroutine correction
  integer                          :: i,n
  real(r8_), dimension(:), pointer :: RR_RefPulse,corr0_RefPulse
  real(r8_), dimension(:), pointer :: Pmod,Tmod,RRmes,rho,freq_to_wind_fac,&
                                      corr0,corr0dR,corr0dR_RefPulse,corr0dT,&
                                      corr0dP,corr0drho
  logical                          :: do_Mie_corr
  integer                          :: error_flag
  TYPE(RBC_DataType)               :: RBC
  character(len=256)               :: filename
  !  #]
  !  #[ program code
  ! init 
  nullify(RR_RefPulse,corr0_RefPulse)
  nullify(Pmod,Tmod,RRmes,rho,freq_to_wind_fac,corr0,corr0dR,corr0dR_RefPulse,corr0dT,corr0dP,corr0drho)
  nullify(RBC%RBC_DS)

  print *,'loading RBC file:'
  filename(:) = ' '
  filename = 'AE_TEST_AUX_RBC_L2_20071003T123456_20081002T123456_0001'
  call Load_Rayl_Brill_Tables(RBC, filename, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Load_Rayl_Brill_Tables")

  print *,'setting up input profiles'
  n=3
  allocate(RR_RefPulse(n),corr0_RefPulse(n))
  allocate(Pmod(n),Tmod(n),RRmes(n),rho(n),freq_to_wind_fac(n))
  allocate(corr0(n),corr0dR(n),corr0dR_RefPulse(n),corr0dT(n),corr0dP(n),corr0drho(n))
  RR_RefPulse=(/-0.2_r8_,0._r8_,0.3_r8_/)
  Pmod=(/10._r8_,510._r8_,1010._r8_/)
  Tmod=(/200._r8_,250._r8_,300._r8_/)
  RRmes=(/-0.3_r8_,0._r8_,0.4_r8_/)
  rho=(/10._r8_,10._r8_,10._r8_/)
  freq_to_wind_fac(:)=-0.5_r8_*lambda

  print *,'Test_correction: ',n,' points in input for function correction'
  print *,' Pmod Tmod   RRmes  rho    RR_RefPulse'
  print *,"REALACC(6)"
  do i=1,n
    print '(F6.1,1X,F5.1,1X,F6.3,1X,F7.3,1X,F8.3)',Pmod(i),Tmod(i),RRmes(i),&
                                                   rho(i),RR_RefPulse(i)
  enddo
  print *,"ENDREALACC"

  ! call the subroutine Rayl_Brill_Proc whichn loads all tables at the first
  ! call and then calls correction()
  error_flag = no_error
  do_Mie_corr=.true.  ! switch on Mie correction
  print *,'Calling Rayl_Brill_Proc'
  call Rayl_Brill_Proc(RBC,&
                       RR_RefPulse,&
                       Pmod,Tmod,RRmes,rho,freq_to_wind_fac, do_Mie_corr,&
                       corr0_RefPulse,&
                       corr0,corr0dR,corr0dR_RefPulse,&
                       corr0dT,corr0dP,corr0drho,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"correction")

  print *,"REALACC(6)"
  print '(A,3G20.12)',"corr0_RefPulse(1:3)=",corr0_RefPulse(1:3)
  print '(A,3G20.12)',"corr0    (1:3)=",corr0(1:3)
  print '(A,3G20.12)',"corr0dR  (1:3)=",corr0dR(1:3)
  print '(A,3G20.12)',"corr0dR_RefPulse  (1:3)=",corr0dR_RefPulse(1:3)
  print '(A,3G20.12)',"corr0dT  (1:3)=",corr0dT(1:3)
  print '(A,3G20.12)',"corr0dP  (1:3)=",corr0dP(1:3)
  print '(A,3G20.12)',"corr0drho(1:3)=",corr0drho(1:3)
  print *,"ENDREALACC"

  ! free up memory
  deallocate(RR_RefPulse,corr0_RefPulse)
  deallocate(Pmod,Tmod,RRmes,rho,freq_to_wind_fac,corr0,corr0dR,corr0dR_RefPulse,corr0dT,corr0dP,corr0drho)
  call Unload_Rayl_Brill_Tables(RBC)

  print *,'done'
  !  #]
end program Test_Rayl_Br_Proc

