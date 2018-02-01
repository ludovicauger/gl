MODULE LUT_RayCalib_handling
  !  #[ Description:
  !
  ! Modifications: 
  !   26-Apr-2006  G.J. Marseille, initial version
  !   19-Sep-2006  J. de Kloe,     added TableLoaded switch,
  !                                removed double code from Read_LUT_RayCalib
  !   02-Oct-2007  J. de Kloe      added code to use RBC file in stead of the
  !                                custom binary RayCalib file
  !   05-Oct-2007  J. de Kloe      added some missing intents
  !   16-Jan-2008  J. de Kloe      phase out integer kind i_
  !   28-Apr-2014  J. de Kloe      switch to different hunt subroutine
  !   09-Mar-2017  J. de Kloe      integrate changes needed by the updated
  !                                Opt. Prop. code by G.J.Marseille
  !   16-Jun-2017  J. de Kloe      added some logging calls in case of errors
  !   07-Jul-2017  J. de Kloe      prevent double work
  !
  !  #]
  !  #[ Modules used:

  USE rbc_datastructure, only: RBC_DataType
  USE AuxCal_DataStructure, only: AuxCal_DataType
  USE EE_CFI_Datatypes, only: GetIntAs, maxlen_IntAs, IntAs

  ! support modules 
  USE numerics    , only: r8_, missing_indicator_real
  USE LunManager  , only: get_lun, free_lun
  USE ErrorHandler, only: no_error,error_opening_file,error_allocate, &
                          error_programming
  USE interp1     , only: HUNT_JdK
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
       log_science_warn,log_error
  !  #]
  !  #[ variables

  implicit none
  
  ! global variables used for AUX_RBC LUT handling  
  logical, save :: RBC_TableLoaded = .false.
  real(r8_), allocatable, dimension (:), &
       save :: RBC_rPtab, RBC_rTtab, RBC_rFtab
  real(r8_), allocatable, dimension (:,:,:), save :: rNa, rNb

  ! global variables used for AUX_CAL LUT handling
  logical, save :: CAL_TableLoaded = .false.
  real(r8_), save :: Kray  ! Rayleigh channel constant calibration value
  real(r8_), allocatable, dimension (:), &
       save :: CAL_rPtab, CAL_rTtab, CAL_rFtab, rC2
  real(r8_), allocatable, dimension (:,:,:), save :: rC1
  !  #]
contains
  !---------------------------
  SUBROUTINE copy_RBC_AB_data(RBC, error_flag)
    !  #[ copy the data to easy to use 1D/3D arrays
    ! Copy the rather complicated datastructure that holds the calibration
    ! values to simple global 1D and 3D arrays for easier use.
    ! Use global array to do the copying only once,
    ! to prevent a lot of double work.
 
    ! inputs/outputs
    TYPE(RBC_DataType), intent(in)  :: RBC
    integer,            intent(out) :: error_flag

    ! note: the next global arrays are filled with data after
    ! calling this subroutine: RBC_rPtab, RBC_rTtab, RBC_rFtab, rNa, rNb
    
    ! local variables
    integer    :: i,j,k,AllocStatus
    integer    :: nP, nT, nF

    error_flag = no_error

    nP = size(RBC%RBC_DS%Nab_PTFd)
    nT = size(RBC%RBC_DS%Nab_PTFd(1)%Nab_TFd)
    nF = size(RBC%RBC_DS%Nab_PTFd(1)%Nab_TFd(1)%Na_Fd)
    
    allocate(RBC_rPtab(nP), RBC_rTtab(nT), RBC_rFtab(nF), STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error, "Allocation error in copy_RBC_AB_data")
       error_flag = error_allocate
       return
    end if
    
    allocate(rNa(nP, nT, nF), rNb(nP, nT, nF), STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error, "Allocation error in copy_RBC_AB_data")
       error_flag = error_allocate
       return
    end if
    
    RBC_rPtab = REAL(RBC%RBC_DS%P_Grid/100)  ! need Pressures in hPa
    RBC_rTtab = REAL(RBC%RBC_DS%T_Grid/100)  ! need Temperatures in K
    RBC_rFtab = REAL(RBC%RBC_DS%Fd)          ! in Hz
       
    !Na_F(nP,nT,nfd)
    do i=1,nP
       do j=1,nT
          do k=1,nF
             rNa(i,j,k) =REAL(RBC%RBC_DS%Nab_PTFd(i)%Nab_TFd(j)%Na_Fd(k)) ! in Hz
             rNb(i,j,k) =REAL(RBC%RBC_DS%Nab_PTFd(i)%Nab_TFd(j)%Nb_Fd(k)) ! in Hz
          end do
       end do
    end do

    ! remember that we have the table in memory
    RBC_TableLoaded = .true.
 
  END SUBROUTINE Copy_RBC_AB_data
    !  #]
  SUBROUTINE LUT_RBC_Intpol(Temp,PresshPa,Freq_wind,RayCal,error_flag)
    !  #[

    !  Description:
    !    This routine retrieves the Rayleigh calibration factor (C1) from
    !    lookup tables in the RBC datastructure. 
    !    The lookup table inlcudes the number of counts on the
    !    Rayleigh channels A and B as a function of pressure, temperature and
    !    Doppler shifted frequency.
    !
    ! Input
    ! =====
    !    Temp       ! Temperature (K)
    !    PresshPa   ! Pressure (hPa)
    !    Freq_wind  ! Frequency of Doppler shift (Hz)
    !    Lookup table in binary format
    !
    ! Output
    ! ======
    !    RayCal     ! Rayleigh channel calibration value
    !    error_flag ! success or not
    !
    ! Implicit imput:
    !    copied values from the RBC datastructure
    !    in rPtab,rTtab,rFtab, rNa, rNb arrays
    !    using dimensions nT, nP, nfd
    !
    ! Method
    ! ======
    !    Interpolate table to input values    
    !
    ! Modifications:
    ! =============
    !    26-apr-2006 G.J. Marseille, initial version
    !    19-sep-2006 J. de kloe, added error_flag and TableLoaded switch
    !           and changed press unit to hPa to prevent double conversion
    !    28-jan-2008 G.J. Marseille, The frequency unit in the new RBC tables
    !                                is in Hz instead of MHz. 
    ! 
    ! ===========================================================

    ! I/O variables
    real(r8_),          intent(in)  :: Temp,PresshPa,Freq_wind
    real(r8_),          intent(out) :: RayCal ! result
    integer,            intent(out) :: error_flag
    
    ! local variables
    real(r8_) :: rNa_int, rNb_int
    integer    :: nP, nT, nF
    
    ! ========================================================
    !
    ! init

    error_flag = no_error
    RayCal = missing_indicator_real

    ! RBC data should have been copied by the init routine
    ! to be sure, check the TableLoaded switch
    IF (.not. RBC_TableLoaded) THEN
       call logmsg(log_error, "ERROR: RBC file was not loaded before use ...")
       error_flag = error_programming
       return
    END IF

    nP = size(RBC_rPtab)
    nT = size(RBC_rTtab)
    nF = size(RBC_rFtab)

    ! ============  Interpolate calibration table  ==============
    call INTERP_3D(RBC_rPtab, nP, PresshPa,  &
                   RBC_rTtab, nT, Temp,      &
                   RBC_rFtab, nF, Freq_wind, &
                   rNa, rNa_int)
    call INTERP_3D(RBC_rPtab, nP, PresshPa,  &
                   RBC_rTtab, nT, Temp,      &
                   RBC_rFtab, nF, Freq_wind, &
                   rNb, rNb_int)

    ! Add counts in Rayleigh channels A and B
    RayCal = rNa_int+rNb_int
    
    return
    
  END SUBROUTINE LUT_RBC_Intpol
  !  #]
  SUBROUTINE Unload_RBC_AB_data
    !  #[
    if (allocated(RBC_rPtab)) deallocate(RBC_rPtab)
    if (allocated(RBC_rTtab)) deallocate(RBC_rTtab)
    if (allocated(RBC_rFtab)) deallocate(RBC_rFtab)
    if (allocated(rNa))       deallocate(rNa)
    if (allocated(rNb))       deallocate(rNb)

    ! remember that we have the table no longer in memory
    RBC_TableLoaded = .false.
    
  END SUBROUTINE Unload_RBC_AB_data
    !  #]
  !---------------------------
  SUBROUTINE copy_AUXCAL_data(AuxCal, error_flag)
    !  #[ copy the data to easy to use 1D/3D arrays
    ! Copy the rather complicated datastructure that holds the calibration
    ! values to simple global 1D and 3D arrays for easier use.
    ! Use global array to do the copying only once,
    ! to prevent a lot of double work.
 
    ! inputs/outputs
    TYPE(AuxCal_DataType), intent(in)  :: AuxCal
    integer,               intent(out) :: error_flag

    ! note: the next global arrays are filled with data after
    ! calling this subroutine: CAL_rPtab, CAL_rTtab, CAL_rFtab, rC1, rC2
    
    ! local variables
    integer    :: i,j,k,AllocStatus
    integer    :: nP, nT, nF

    error_flag = no_error
    if (CAL_TableLoaded) return ! nothing to do in this case
    
    ! K_ray
    Kray = AuxCal%CAL_DS%Cal_Coeff_Ray%K_ray

    nP = size(AuxCal%CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P)
    nT = size(AuxCal%CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)%&
                     Cal_Coeff_Ray_PT)
    nF = size(AuxCal%CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(1)%&
                     Cal_Coeff_Ray_PT(1)%Cal_Coeff_Ray_PTFd)

    allocate(CAL_rPtab(nP), CAL_rTtab(nT), CAL_rFtab(nF), STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error, "Allocation error in copy_AUXCAL_data")
       error_flag = error_allocate
       return
    end if
    
    allocate(rC1(nP,nT,nF), STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error, "Allocation error in copy_AUXCAL_data")
       error_flag = error_allocate
       return
    end if

    allocate(rC2(nF), STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error, "Allocation error in copy_AUXCAL_data")
       error_flag = error_allocate
       return
    end if

    ! pressure (hPa)
    CAL_rPtab = REAL(AuxCal%CAL_DS%P_Grid(:)/100._r8_)  ! need Pressures in hPa
    CAL_rTtab = REAL(AuxCal%CAL_DS%T_Grid(:)/100._r8_)  ! need Temperatures in K
    CAL_rFtab = REAL(AuxCal%CAL_DS%Fd_Grid(:))          ! Doppler shifted frequency in GHz
       
    !rC1(nP,nT,nfd)
    do i=1,nP
       do j=1,nT
          do k=1,nF
             rC1(i,j,k) = REAL(AuxCal%CAL_DS%Cal_Coeff_Ray%Cal_Coeff_Ray_P(i)%Cal_Coeff_Ray_PT(j)%Cal_Coeff_Ray_PTFd(k)%C1)
          end do
       end do
    end do

    !rC2(nfd)
    do k=1,nF
       rC2 = REAL(AuxCal%CAL_DS%Cal_Coeff_Mie%Cal_Coeff_Mie_Fd(k)%C2)
    enddo

    ! remember that we have the table in memory
    CAL_TableLoaded = .true.
 
  END SUBROUTINE copy_AUXCAL_data
    !  #]
  SUBROUTINE LUT_CAL_Intpol(Temp,PresshPa,Freq_wind,rC1_intp,error_flag)
    ! used to be named: LUT_RayCalib_Intpol
    !  #[
    !  Description:
    !    This routine retrieves the Rayleigh calibration factor (C1) from
    !    a lookup table. The values are a function of pressure, temperature and
    !    Doppler shifted frequency.
    !
    ! Input
    ! =====
    !    Temp       ! Temperature (K)
    !    PresshPa   ! Pressure (hPa)
    !    Freq_wind  ! Frequency of Doppler shift (MHz)
    !    Lookup table in binary format
    !
    ! Output
    ! ======
    !    rC1_intp   ! interpolated C1 calibration value
    !    error_flag ! success or not
    !
    ! Method
    ! ======
    !    Interpolate table to input values    
    !
    ! Modifications:
    ! =============
    !    26-apr-2006 G.J. Marseille, initial version
    !    19-sep-2006 J. de kloe, added error_flag and TableLoaded switch
    !           and changed press unit to hPa to prevent double conversion
    !    12-sep-2016 G.J. Marseille, add 1D interpolation for cross-talk 
    !           parameter    
    ! 
    ! ===========================================================

    ! I/O variables
    real(r8_), intent(in)  :: Temp,PresshPa,Freq_wind
    real(r8_), intent(out) :: rC1_intp ! result
    integer,   intent(out) :: error_flag

    ! local variables
    integer    :: nP, nT, nF
    
    ! ========================================================
    !
    ! init

    error_flag = no_error
    rC1_intp = missing_indicator_real

    ! CAL data should have been copied by the init routine
    ! to be sure, check the CAL_TableLoaded switch
    IF (.not. CAL_TableLoaded) THEN
       error_flag = error_programming
       call logmsg(log_error, "AUX_CAL file was not loaded before use.")
       return
    END IF

    nP = size(CAL_rPtab)
    nT = size(CAL_rTtab)
    nF = size(CAL_rFtab)

    ! ============  Interpolate 3D calibration table  ==============
    call INTERP_3D(CAL_rPtab, nP, PresshPa,  &
                   CAL_rTtab, nT, Temp,      &
                   CAL_rFtab, nF, Freq_wind, &
                   rC1, rC1_intp)

    return
    
  END SUBROUTINE LUT_CAL_Intpol
  !  #]
  SUBROUTINE Unload_CAL_data
    !  #[
    if (allocated(CAL_rPtab)) deallocate(CAL_rPtab)
    if (allocated(CAL_rTtab)) deallocate(CAL_rTtab)
    if (allocated(CAL_rFtab)) deallocate(CAL_rFtab)
    if (allocated(rC1))       deallocate(rC1)
    if (allocated(rC2))       deallocate(rC2)

    ! remember that we have the table no longer in memory
    CAL_TableLoaded = .false.
    
  END SUBROUTINE Unload_CAL_data
    !  #]
  !---------------------------
  SUBROUTINE INTERP_3D(x1,n1,v1,x2,n2,v2,x3,n3,v3,y3d,yint)
    !  #[
    ! This routine computes the interpolated value in a 3-dimensional array.
    ! 
    ! Input
    ! =====
    !    for i=1,2,3:
    !    xi(1:ni) : array of input values
    !    ni       : array size of x1
    !    vi       : interpolation value for array x1
    !    y3d      : 3-dimensional table
    !
    !  Output
    !  ======
    !    yint     : interpolated table value
    !    
    ! Method
    ! ======
    !    For each input array the locations enclosing the interpolation
    !    value (vi) are found, using the HUNT routine, followed by 
    !    linear interpolation.
    !
    !
    ! ===================================================================
  
    ! I/O variables
    integer,   intent(in)  :: n1,n2,n3
    real(r8_), intent(in)  :: v1,v2,v3
    real(r8_), intent(in)  :: x1(1:n1),x2(1:n2),x3(1:n3),y3d(n1,n2,n3)
    real(r8_), intent(out) :: yint
    !integer,   intent(out) :: error_flag

    ! local variables
    integer   :: i2,i3
    integer   :: iLoc,ilow(3),iHigh(3)
    real(r8_) :: y1,dy,dz
    real(r8_) :: yy(2,2,2),xy(2),zz(2),ddx(3)
  
    ! =======   Find the locations in the input arrays 
    ! =======   that enclose the interpolation value
    !
    ! checking for table boundaries is done inside the 
    ! hunt_table routine defined below

    ! 1) 1st input array
    call hunt_table(n1,x1,v1,iLoc)
    ilow(1)  = iLoc
    iHigh(1) = iLoc+1
    !
    ! 2) 2nd input array
    call hunt_table(n2,x2,v2,iLoc)
    ilow(2)  = iLoc
    iHigh(2) = iLoc+1
    !
    ! 3) 3rd input array
    call hunt_table(n3,x3,v3,iLoc)
    ilow(3)  = iLoc
    iHigh(3) = iLoc+1
    
    !  print*,ilow(1),iHigh(1),ilow(2),iHigh(2),ilow(3),iHigh(3)
    
    ! =======   Linear Interpolation
    
    ddx(1) = (v1-x1(ilow(1)))/(x1(ihigh(1))-x1(ilow(1)))
    ddx(2) = (v2-x2(ilow(2)))/(x2(ihigh(2))-x2(ilow(2)))
    ddx(3) = (v3-x3(ilow(3)))/(x3(ihigh(3))-x3(ilow(3)))
    
    yy(1,1,1) = y3d(ilow(1) ,ilow(2) ,ilow(3))
    yy(1,1,2) = y3d(ilow(1) ,ilow(2) ,ihigh(3))
    yy(1,2,1) = y3d(ilow(1) ,ihigh(2),ilow(3))
    yy(1,2,2) = y3d(ilow(1) ,ihigh(2),ihigh(3))
    yy(2,1,1) = y3d(ihigh(1),ilow(2) ,ilow(3))
    yy(2,1,2) = y3d(ihigh(1),ilow(2) ,ihigh(3))
    yy(2,2,1) = y3d(ihigh(1),ihigh(2),ilow(3))
    yy(2,2,2) = y3d(ihigh(1),ihigh(2),ihigh(3))
    
    do i3=1,2
       do i2=1,2
          y1=yy(1,i2,i3)
          dy=yy(2,i2,i3)-y1
          xy(i2)=y1+dy*ddx(1)
       enddo
     
       dy=xy(2)-xy(1)
       zz(i3)=xy(1)+dy*ddx(2)
    enddo
  
    dz=zz(2)-zz(1)
    yint=zz(1)+dz*ddx(3)
  
    !  write(*,*) yy(1,1,1),yy(1,1,2),yy(1,2,1),yy(1,2,2)
    !  write(*,*) yy(2,1,1),yy(2,1,2),yy(2,2,1),yy(2,2,2)
    !  print*,''
    !  print*,'yint ',yint  
    
  END SUBROUTINE INTERP_3D
  !  #]
  SUBROUTINE HUNT_TABLE(n,xx,x,iLoc)
    !  #[
    ! Extension of rount HUNT:
    !   1) to provide an initial guess
    !   2) To give warnings if values are out of array range
    ! 
    ! Input
    ! =====
    !    xx       : array of input values
    !    n        : array size of x 
    !    x        : interpolation value for array x
    !    iLoc     : initial guess
    !
    !  Output
    !  ======
    !    iLoc     : value such that x is between xx(i0) and xx(i0+1)
    !    
    !  
    !
    ! ===================================================================

    ! I/O variables
    integer,   intent(in)    :: n
    integer,   intent(inout) :: iLoc
    real(r8_), intent(in)    :: x,xx(1:n)
    
    ! local variables
    real(r8_) :: res
  
    ! Estimate array resolution
    res=1._r8_
    if (n .gt. 1) then
       res=abs(xx(n)-xx(1))/(n-1)
    endif
    
    ! safety catch. This should never happen!
    if (res .le. 0._r8_ ) res=1._r8_

    iLoc=INT(x/res)                  ! initial estimate
    call hunt_JdK(n,xx,x,iLoc)
    if (iLoc .eq. 0) then
       write(*,*) 'INTERP_3D: WARNING. value out of table range '
       iLoc=1
    endif
    if ( iLoc .eq. n) then
       write(*,*) 'INTERP_3D: Warning. value out of table range '
       iLoc=n-1
    endif
  
  END SUBROUTINE HUNT_TABLE
  !  #]
  !---------------------------
END MODULE LUT_RayCalib_handling
