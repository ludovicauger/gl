MODULE BATOR_DECODNETCDF_MOD

!**************************************************************************************************
! Source Filename  | bator_decodnetcdf_mod.F90
! Author           | F. GUILLAUME (CNRM/GMAP/OBS)
! Creation Date    | 31/07/2015
!--------------------------------------------------------------------------------------------------
! Description : decoding NETCDF files module
!--------------------------------------------------------------------------------------------------
! Subroutines :
!              ExpandNetcdfFile
!              seviri
!**************************************************************************************************

USE PARKIND1, ONLY       : jpim , jprb, jpib
USE YOMHOOK , ONLY       : lhook, Dr_Hook
USE BATOR_MODULE, ONLY   : batout, rabsi, zent, nciotp, ncirfl, ncioch, clsid, &
                         & ncialt, ncilon, ncidat, zentsup, zwagon, ncietm, &
                         & ncilat, ncirln, ncinlv, ncietm, rabso, ncilet, &
                         & ncistd, tref_ficobs, NFTS_SEVIRI, NF_SATOBSSEL,&
                         & INbTypeNetcdf, netconfig, netcdffileconfig,&
                         & nabso, radians, nulout,zsampl_radar,abor1

USE BATOR_DATETIME_MOD,ONLY : TDate, NewDate, AddDate, ReturnDateArray, VerifDate
USE NETCDF

IMPLICIT NONE
PRIVATE

PUBLIC :: ExpandNetcdfFile

TYPE var
  INTEGER(KIND=jpim)                                   :: VarId   = -1
  INTEGER(KIND=jpim)                                   :: NDims   = 0
  INTEGER, DIMENSION(nf90_max_var_dims)                :: DimIds  = 0
  REAL(KIND=jprb)                                      :: scale   = 1._jprb
  REAL(KIND=jprb)                                      :: offset  = 0._jprb
  REAL(KIND=jprb)                                      :: missing = 0._jprb
  REAL(KIND=jprb), DIMENSION(:,:), POINTER             :: values => NULL()
END TYPE var

CONTAINS

!**************************************************************************************************
! Subroutine/Function | ExpandNetcdfFile
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 03/08/2015
!--------------------------------------------------------------------------------------------------
! Description : open NETCDF files and launch required decoding subroutine according to the sensor.
!--------------------------------------------------------------------------------------------------
! Global Variables : netconfig (bator_module.F90)
!                    INbTypeNetcdf (bator_module.F90 - can be previously initialized via namelist)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
subroutine ExpandNetcdfFile(filename,kobs,kw,kfic,TabSlots,err)

! 01 variables declaration
! ------------------------

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  CHARACTER(LEN=*), INTENT(IN)     :: filename
  CHARACTER(LEN=256)               :: cl_error
  INTEGER(KIND=jpim),INTENT(OUT)   :: err
  INTEGER(KIND=jpim),INTENT(INOUT) :: kobs
  INTEGER(KIND=jpim),INTENT(IN)    :: kfic
  INTEGER(KIND=jpib),INTENT(INOUT) :: kw
  INTEGER(KIND=jpim)               :: iret, ncid, kerrtype, NoConfig
  INTEGER(KIND=jpim),DIMENSION(50) :: iterr
  REAL(KIND=jprb)                  :: zhook_handle

  NoConfig     = 1
  err          = 0
  kerrtype     = 0
  iterr(:)     = 0

  IF (lhook) CALL dr_hook('ExpandNetcdfFile',0,zhook_handle)

  DO WHILE (TRIM(netconfig(NoConfig)%ssensor) /= TRIM(TREF_FICOBS(kfic)%type) .and. NoConfig <= SIZE(netconfig(:)))
    NoConfig = NoConfig + 1
  ENDDO

    iret = nf90_open(path=filename,ncid=ncid,mode=NF90_NOWRITE)
    IF (iret /= nf90_noerr) CALL Abor1('ERR : lecnetcdf0  Pb ouverture ')

    SELECT CASE (TRIM(netconfig(NoConfig)%ssensor))
    CASE ('seviri')
      CALL Seviri(kobs,kw,ncid,netconfig(NoConfig),TabSlots,iterr(:))
    END SELECT
    iret = nf90_close(ncid)
  call PrintMessages(netconfig(NoConfig)%ssensor,iterr,kerrtype)

  IF (lhook) CALL dr_hook('ExpandNetcdfFile',1,zhook_handle)

end subroutine ExpandNetcdfFile


!**************************************************************************************************
! Subroutine/Function | PrintMessages
! Source Filename     | bator_decodenetcdf_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 07/08/2015
!--------------------------------------------------------------------------------------------------
! Description : print warning and information messages from decoding subroutines.
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE PrintMessages(sensor,iterr,kerrtype)

  CHARACTER(LEN=16),                 INTENT(IN) :: sensor
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(IN) :: iterr
  INTEGER(KIND=jpim), INTENT(IN)                :: kerrtype
  REAL(KIND=jprb)                               :: zhook_handle

  IF (lhook) CALL dr_hook('PrintMessages',0,zhook_handle)

  SELECT CASE (sensor)
  CASE ('seviri')
    IF (iterr(1) > 0) WRITE(batout,'(5X,"WARNING - bad value for time :",15X,I9)') iterr(1)
    IF (iterr(2) > 0) WRITE(batout,'(5X,"WARNING - Incorrect date found :",13X,I9)') iterr(2)
    IF (iterr(3) > 0) WRITE(batout,'(5X,"WARNING - general attribute not in dataset :",1X,I9)') iterr(3)
    IF (iterr(4) > 0) WRITE(batout,'(5X,"WARNING - variable not in dataset :",9X,I9)') iterr(4)
    IF (iterr(5) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Lat/lon :",15X,I9)') iterr(5)
    IF (iterr(6) > 0) WRITE(batout,'(5X,"values outside [100,500] :",18X,I9)') iterr(6)
    IF (iterr(7) > 0) WRITE(batout,'(5X,"WARNING - required data not found in dataset- file skipped ")')
  CASE DEFAULT
  END SELECT

  IF (lhook) CALL dr_hook('PrintMessages',1,zhook_handle)

END SUBROUTINE PrintMessages

!**************************************************************************************************
! Subroutine/Function | Print_Satsel
! Source Filename     | bator_decodnetcdf_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 11/08/2015
!--------------------------------------------------------------------------------------------------
! Description : impression des parametres de selection des observations de la structure nf_satobsel.
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Print_Satsel(struct,sid,iret)

  TYPE(nf_satobssel),INTENT(INOUT) :: struct
  INTEGER(KIND=jpim),INTENT(INOUT) :: iret
  INTEGER(KIND=jpim),INTENT(IN)    :: sid
  integer(kind=jpim)               :: i
  REAL(KIND=jprb)                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('Print_Satsel',0,zhook_handle)

  iret = 0
  IF (struct%Channels(1) == -9) iret = 1

  IF (struct%LPrint) THEN
    WRITE(batout,'("*** Selection des observations pour SID ",I4)') sid
    WRITE(batout,'("  - Selection en Fov & Scanline     : 1/",I4)') struct%saut

    SELECT CASE (struct%Channels(1))
    CASE(-9)
      WRITE(batout,*) "    - WARNING : Aucun canal n'est selectionne."
    CASE(-1)
      WRITE(batout,*) "    - Tous les canaux sont selectionnes."
    CASE DEFAULT
      i = 1
      WRITE(batout,*) " - liste des canaux : "
      DO WHILE (struct%Channels(i) >= 0)
        i = i + 1
      ENDDO
      WRITE(batout,*) struct%Channels(1:i-1)
    END SELECT
    struct%LPrint = .FALSE.
  ENDIF

  IF (lhook) CALL Dr_Hook('Print_Satsel',1,zhook_handle)

END SUBROUTINE Print_Satsel

!**************************************************************************************************
! Subroutine/Function | SelChannels
! Source Filename     | bator_decodnetcdf_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 11/08/2015
!--------------------------------------------------------------------------------------------------
! Description : selection des donnees (satellites) par canaux.
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************

#ifdef __INTEL_COMPILER

#define SelChannels(Channel,Struct) ((Struct%Channels(1) == -1) .OR. \
    (ANY(Struct%Channels(1:Struct%NbChannels) .EQ. Channel)))

#else

FUNCTION SelChannels(Channel,Struct)

  LOGICAL                       :: SelChannels
  INTEGER(KIND=jpim),INTENT(IN) :: Channel
  TYPE(nf_satobssel),INTENT(IN) :: Struct
  REAL(KIND=jprb)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('SelChannels',0,zhook_handle)

  IF (Struct%Channels(1) == -1 ) THEN
    SelChannels = .TRUE.
  ELSE
    SelChannels = ANY(Struct%Channels(1:Struct%NbChannels) .EQ. Channel)
  ENDIF

  IF (lhook) CALL Dr_Hook('SelChannels',1,zhook_handle)

END FUNCTION SelChannels

#endif


!**************************************************************************************************
! Subroutine/Function | Get_Variable_Att
! Source Filename     | bator_decodnetcdf_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 31/08/2015
!--------------------------------------------------------------------------------------------------
! Description : recupere les attributs scale_factor, add_offset, _FillValues, en fonction de typef.
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Get_Variable_Att(ncid,variable,typef)

  TYPE(var),INTENT(INOUT)          :: variable
  INTEGER(KIND=jpim),INTENT(IN)    :: typef,ncid
  INTEGER(KIND=jpim)               :: iret
  REAL(KIND=jprb)                  :: tampon
  REAL(KIND=jprb)                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('Get_Variable_Att',0,zhook_handle)

  iret = 0

  iret = nf90_get_att(ncid,Variable%VarId,'scale_factor',tampon)
  IF (iret == nf90_noerr) Variable%scale = tampon
  iret = nf90_get_att(ncid,Variable%VarId,'add_offset',tampon)
  IF (iret == nf90_noerr) Variable%offset = tampon
  iret = nf90_get_att(ncid,Variable%VarId,'_FillValue',tampon)
  IF (iret == nf90_noerr) THEN
    Variable%missing = tampon
  ELSE
    SELECT CASE (typef)
    CASE(NF90_BYTE)
      Variable%missing = NF90_FILL_BYTE
!      print *, "missing byte = ",NF90_FILL_BYTE
!    CASE(NF90_CHAR)
!      Variable%missing = NF90_FILL_CHAR
!      print *, "missing char = ",NF90_FILL_CHAR
    CASE(NF90_SHORT)
      Variable%missing = NF90_FILL_SHORT
!      print *, "missing shor = ",NF90_FILL_SHORT
    CASE(NF90_INT)
      Variable%missing = NF90_FILL_INT
!      print *, "missing int  = ",NF90_FILL_INT
    CASE(NF90_FLOAT)
      Variable%missing = NF90_FILL_FLOAT
!      print *, "missing floa = ",NF90_FILL_FLOAT
    CASE(NF90_DOUBLE)
      Variable%missing = NF90_FILL_DOUBLE
!      print *, "missing doub = ",NF90_FILL_DOUBLE
    END SELECT
  ENDIF

  IF (lhook) CALL Dr_Hook('Get_Variable_Att',1,zhook_handle)

END SUBROUTINE Get_Variable_Att

!**************************************************************************************************
! Subroutine/Function | Seviri
! Source Filename     | bator_decodnetcdf_mod.F90
! Author              | F. GUILLAUME
! Creation Date       | 03/08/2015
!--------------------------------------------------------------------------------------------------
! Description : decodage des donnees SEVIRI
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Seviri(kobs,kw,ncid,netconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                      :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                      :: kw
  INTEGER(KIND=jpim), INTENT(IN)                         :: ncid
  TYPE(netcdffileconfig), INTENT(IN)                     :: netconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT)       :: iterr
  CHARACTER(LEN=256)                                     :: cl_error
  INTEGER(KIND=jpim)                                     :: iobs0, i, j, k, sid, typef
  INTEGER(kind=jpim)                                     :: iret, iretalloc, ForceExit
  INTEGER(KIND=jpim) ,DIMENSION(6)                       :: t_date
  INTEGER, DIMENSION(nf90_max_var_dims)                  :: Length
  REAL(KIND=jprb)                                        :: DateOffset, tampon
  TYPE(TDATE)                                            :: ObsDate
  REAL(KIND=jprb)                                        :: zhook_handle
  LOGICAL                                                :: VarOK = .FALSE., ChanOK = .FALSE., GattOK = .FALSE.
  LOGICAL                                                :: DatOK = .FALSE.
  
  TYPE canaux
    TYPE(var), POINTER                                   :: p => NULL()
  END TYPE canaux
  TYPE(var) ,DIMENSION(SIZE(netconfig%var_name)), TARGET :: TVar

! some variables to manage data 
  TYPE(var), POINTER                                               :: time => NULL()
  TYPE(var), POINTER                                               :: lat => NULL()
  TYPE(var), POINTER                                               :: lon => NULL()
  TYPE(var), POINTER                                               :: sat_azi_ang => NULL()
  TYPE(var), POINTER                                               :: sat_zen_ang => NULL()
  TYPE(var), POINTER                                               :: CTP => NULL()
  TYPE(var), POINTER                                               :: CT => NULL()
  TYPE(var), POINTER                                               :: CTP_QUALITY => NULL()
  TYPE(var), POINTER                                               :: CT_QUALITY => NULL()
  TYPE(canaux), DIMENSION(max(8,netconfig%NbChannels))             :: channels
  CHARACTER(LEN=nf90_max_name)                                     :: gatt_satid
  INTEGER(KIND=jpim),dimension(:,:),allocatable                    :: inputCtQ, OutputCtQ, InputCt
  CHARACTER(LEN=12)              :: NcmlVers, NwcSafVers

  ForceExit = 1

  IF (lhook) CALL dr_hook('Seviri',0,zhook_handle)
  
! checks listed variables in param.cfg, gets attributes and values, and maps pointers
  iret = nf90_get_att(ncid,nf90_global,'ncml_version',NcmlVers)
  iret = nf90_get_att(ncid,nf90_global,'nwc_saf_algorith_version',NwcSafVers)
  write(batout,'("ncml v. ",A," nwc_saf v. ",A,".")') trim(NcmlVers),trim(NwcSafVers)

  DO i=1, SIZE(TVar)
    iret = nf90_inq_varid(ncid,netconfig%var_name(i),Tvar(i)%VarId)
    IF (iret /= nf90_noerr) THEN
      iterr(4)  = iterr(4) + 1
    ELSE
      iret = nf90_inquire_variable(ncid,TVar(i)%VarId,ndims=TVar(i)%NDims,xtype=typef)
      IF (TVar(i)%NDims /= 0) THEN
        iret = nf90_inquire_variable(ncid,TVar(i)%VarId,dimids=TVar(i)%DimIds(:TVar(i)%NDims))
        DO j=1, TVar(i)%NDims
          iret = nf90_inquire_dimension(ncid,TVar(i)%DimIds(j),len=Length(j))
        ENDDO
        WRITE(batout,'("dimensions du tableau ",A," : ",I5.5," x ",I5.5)') TRIM(netconfig%var_name(i)),Length(1),Length(2)
        ALLOCATE(TVar(i)%values(length(1),length(2)),STAT=iretalloc)
        IF (iretalloc /=0) THEN
          WRITE(cl_error,'("** ERROR : Seviri() cannot allocate ",A)') TRIM(netconfig%var_name(i))
          CALL Abor1(cl_error)
        ENDIF
        iret = nf90_get_var(ncid,TVar(i)%VarId,TVar(i)%values(:,:))
        IF (iret /= nf90_noerr) THEN
          WRITE(cl_error,'("** ERROR : Seviri() cannot read values for ",A,".")') TRIM(netconfig%var_name(i))
          CALL Abor1(cl_error)
        ENDIF
      ENDIF
      CALL Get_Variable_Att(ncid,TVar(i),typef)
      IF (ASSOCIATED(Tvar(i)%values)) THEN
        WHERE (TVar(i)%values(:,:) /= TVar(i)%missing) TVar(i)%values(:,:) = TVar(i)%values(:,:)*TVar(i)%scale+TVar(i)%offset
        WHERE (Tvar(i)%values(:,:) == TVar(i)%missing) TVar(i)%values(:,:) = rabsi
      ENDIF
      SELECT CASE (netconfig%var_name(i))
      CASE('time')
        time => Tvar(i)
      CASE('lat')
        lat => Tvar(i)
      CASE('lon')
        lon => Tvar(i)
      CASE('sat_azi_ang')
        sat_azi_ang => Tvar(i)
      CASE('sat_zen_ang')
        sat_zen_ang => Tvar(i)
      CASE('CTP')
        CTP => Tvar(i)
      CASE('CT')
        CT => Tvar(i)
        IF (trim(NcmlVers) == "2.2" .and. trim(NwcSafVers) == "3.0") then
          where(NINT(CT%values) == 14) CT%values = 18._jprb
          where(NINT(CT%values) == 15) CT%values = 18._jprb
          where(NINT(CT%values) == 13) CT%values = 17._jprb
          where(NINT(CT%values) == 12) CT%values = 16._jprb
          where(NINT(CT%values) == 11) CT%values = 15._jprb
          where(NINT(CT%values) == 10) CT%values = 19._jprb
          where(NINT(CT%values) ==  9) CT%values = 14._jprb
          where(NINT(CT%values) ==  8) CT%values = 12._jprb
          where(NINT(CT%values) ==  7) CT%values = 10._jprb
          where(NINT(CT%values) ==  6) CT%values =  8._jprb
          where(NINT(CT%values) ==  5) CT%values =  6._jprb
        ELSEIF (trim(NcmlVers) /= "2.2" .or. trim(NwcSafVers) /= "2.2") then
          NULLIFY(CT)
        ENDIF
      CASE('CTP_QUALITY')
        CTP_QUALITY => Tvar(i)
      CASE('CT_QUALITY')
        CT_QUALITY => Tvar(i)
        IF (trim(NcmlVers) == "2.2" .and. trim(NwcSafVers) == "3.0") then
          allocate (InputCtQ(Length(1),Length(2)))
          allocate (OutputCtQ(Length(1),Length(2)))
          OutputCtQ = 0
          InputCtq = ibits(NINT(CT_QUALITY%values),3,3)
          where(InputCtq == 3) InputCtQ = 2
          where(InputCtQ == 4) InputCtQ = 3
          call mvbits(InputCtQ,0,2,OutputCtQ,7)
          CT_QUALITY%values = OutputCtQ
          deallocate(OutputCtQ)
          deallocate(InputCtQ)
        ELSEIF (trim(NcmlVers) /= "2.2" .or. trim(NwcSafVers) /= "2.2") then
          NULLIFY(CT_QUALITY)
        ENDIF
      CASE('IR_039')
        channels(1)%p => Tvar(i)
      CASE('WV_062')
        channels(2)%p => Tvar(i)
      CASE('WV_073')
        channels(3)%p => Tvar(i)
      CASE('IR_087')
        channels(4)%p => Tvar(i)
      CASE('IR_097')
        channels(5)%p => Tvar(i)
      CASE('IR_108')
        channels(6)%p => Tvar(i)
      CASE('IR_120')
        channels(7)%p => Tvar(i)
      CASE('IR_134')
        channels(8)%p => Tvar(i)
      END SELECT
    ENDIF
  ENDDO
  VarOK = (ASSOCIATED(time) .AND. ASSOCIATED(lat) .AND. ASSOCIATED(lon) &
            & .AND. ASSOCIATED(sat_azi_ang) .AND. ASSOCIATED(sat_zen_ang) .AND. ASSOCIATED(CTP) &
            & .AND. ASSOCIATED(CT) .AND. ASSOCIATED(CTP_QUALITY) .AND. ASSOCIATED(CT_QUALITY))
  DO i=1, SIZE(netconfig%gatt_name)
    iret = nf90_get_att(ncid,nf90_global,netconfig%gatt_name(i),gatt_satid)
    IF (iret /= nf90_noerr) THEN
      iterr(3)  = iterr(3) + 1
    ELSE
      SELECT CASE(netconfig%gatt_name(i))
      CASE('satid')
        gatt_satid = TRIM(gatt_satid)
        READ(gatt_satid,*) sid
        CALL Print_Satsel(NFTS_SEVIRI(sid),sid,iret)
        IF (iret == 0) GattOK = .TRUE.
      END SELECT
    ENDIF
  ENDDO

  IF (GattOK) THEN
    DO i=1, SIZE(channels)
      ChanOK = (SelChannels(i,NFTS_SEVIRI(sid)) .AND. ASSOCIATED(channels(i)%p) .OR. .NOT.SelChannels(i,NFTS_SEVIRI(sid)))
      IF (.NOT. ChanOK) EXIT
    ENDDO
  ENDIF

  IF (VarOK .AND. ChanOK) THEN
! compute the observational date from dataset
    ObsDate = NewDate((/1970,01,01,0,0,0/))
    ALLOCATE(time%values(1,1))
    iret    = nf90_get_var(ncid,time%VarId,time%values(1,1))
    IF (iret /= nf90_noerr .OR. time%values(1,1) == time%missing) THEN
      iterr(1)  = iterr(1) + 1
    ENDIF
    time%values(1,1) = time%values(1,1)*time%scale+time%offset
    ObsDate          = AddDate(ObsDate,NINT(time%values(1,1),KIND=jpib))
    t_date           = ReturnDateArray(ObsDate)
    IF (.NOT. verifDate(t_date(:),TabSlots)) THEN
      iterr(2)  = iterr(2) + 1
    ELSE
      DatOK = .TRUE.
    ENDIF
  ENDIF
  
  IF (VarOK .AND. ChanOK .AND. DatOK) THEN
    iobs0 = kobs
    fov : DO i= NFTS_SEVIRI(sid)%saut, Length(1), NFTS_SEVIRI(sid)%saut          !nx
      scl : DO j= NFTS_SEVIRI(sid)%saut, Length(2), NFTS_SEVIRI(sid)%saut        !ny

! --- controle lat/lon
        IF (ABS(lat%values(i,j)) > 90._jprb .OR. ABS(lon%values(i,j)) > 180._jprb) THEN
          iterr(5) = iterr(5) + 1
          CYCLE scl
        ENDIF
! --- controle valeur 
        DO k=1, SIZE(channels)
          IF (ASSOCIATED(channels(k)%p) .AND. SelChannels(k,NFTS_SEVIRI(sid))) THEN
            IF (channels(k)%p%values(i,j) < 100._jprb .OR. channels(k)%p%values(i,j) > 500._jprb) THEN
              iterr(6) = iterr(6) + 1
              CYCLE scl
            ENDIF
          ENDIF
        ENDDO

        kobs = kobs + 1

        WRITE(CLSID(kobs),'(5x,I3.3)') sid   ! 71:MSG1 - 72:MSG2

        ZENT(kobs,NCIOTP) = 7                                       ! Observation type (SATEM)
        ZENT(kobs,NCIRFL) = 11111
        ZENT(kobs,NCIOCH) = 211210
        ZENT(kobs,NCIALT) = 36000000                                ! Altitude of the measurements
        ZENT(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3) ! YYYYMMDD
        ZENT(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6) ! HHmm
        ZENT(kobs,NCILAT) = lat%values(i,j)                         ! Latitude
        ZENT(kobs,NCILON) = lon%values(i,j)                         ! Longitude
        ZENT(kobs,NCINLV) = NFTS_SEVIRI(sid)%NbChannels             ! Channels number
        ZENTSUP(kobs,1)   = 29                                      ! SEVIRI sensor number (MDBSSIA)
        ZENTSUP(kobs,2)   = j/NFTS_SEVIRI(sid)%saut                 ! Scan line (MDB_SCANLINE_AT_RADIANCE)
        ZENTSUP(kobs,3)   = i/NFTS_SEVIRI(sid)%saut                 ! Field of view (MDB_SCANPOS_AT_RADIANCE)
        ZENTSUP(kobs,4)   = CT%values(i,j)                          ! Cloud type (MDBCLDNE_1)
        ZENTSUP(kobs,6)   = sat_zen_ang%values(i,j)                 ! Zenithal angle (MDBSAZA)
        ZENTSUP(kobs,7)   = sat_azi_ang%values(i,j)                 ! Azimuthal angle (MDBSABA)
        ZENTSUP(kobs,8)   = CT_QUALITY%values(i,j)                  ! Cloud type QF (MDBCLDNE_2)
        ZENTSUP(kobs,9)   = sat_zen_ang%values(i,j)                 ! Solar zenith (MDBSOZA)
        ZENTSUP(kobs,10)  = sat_azi_ang%values(i,j)                 ! Solar azimuth (MDBSOBA)
        ZENTSUP(kobs,11)  = CTP%values(i,j)                         ! Cloud Top Pressure (MDBCLDTOP_1)
        ZENTSUP(kobs,12)  = CTP_QUALITY%values(i,j)                 ! Cloud Top Pressure QF (MDBCLDTOP_2)

        DO k=1,SIZE(channels)
          IF (ASSOCIATED(channels(k)%p) .AND. SelChannels(k,NFTS_SEVIRI(sid))) THEN
            kw           = kw + 1
            ZWAGON(kw,1) = 119
            ZWAGON(kw,2) = k
            ZWAGON(kw,4) = channels(k)%p%values(i,j)
            ZWAGON(kw,5) = 32783
          ENDIF
        ENDDO
      ENDDO scl
    ENDDO fov
  ELSE
    iterr(7)  = iterr(7) + 1
  ENDIF

! nettoyage
  NULLIFY(time, lat, lon, sat_azi_ang, sat_zen_ang, CTP, CT, CTP_QUALITY, CT_QUALITY)
  DO i=1, netconfig%NbChannels
    NULLIFY(channels(i)%p)
  ENDDO
  DO i=1,size(TVar)
    IF (ASSOCIATED(TVar(i)%values)) DEALLOCATE(TVar(i)%values)
  ENDDO
  iret = nf90_close(ncid)

  IF (lhook) CALL dr_hook('Seviri',1,zhook_handle)

END SUBROUTINE Seviri

END MODULE BATOR_DECODNETCDF_MOD

