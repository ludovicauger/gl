MODULE BATOR_DECODNETCDF_MOD

!**************************************************************************************************
! Source Filename  | bator_decodnetcdf_mod.F90
! Author           | F. GUILLAUME (CNRM/GMAP/OBS)
! Creation Date    | 31/07/2015
!--------------------------------------------------------------------------------------------------
! Description : decoding NETCDF files module
!--------------------------------------------------------------------------------------------------
! Subroutines :
!              PrefetchNetcdf
!              ExpandNetcdfFile
!              PrintMessages
!              PrintSatSel
!              GetVariableAtt
!              Seviri
!              GetVariable
!**************************************************************************************************

<<<<<<< HEAD
USE PARKIND1, ONLY          : jpim , jprb, jpib
=======
USE PARKIND1, ONLY          : jpim , jprd, jpib
>>>>>>> mf-CY46T1_bf.02
USE YOMHOOK , ONLY          : lhook, Dr_Hook
USE VARNO_MODULE, ONLY      : Varno
USE YOMCOCTP, ONLY          : NSATEM,NGTHRB
USE BATOR_MODULE, ONLY      : batout, rabsi,  zent,  zentsup, zwagon, nciotp, ncirfl, ncioch, clsid, &
                            & ncialt, ncilon, ncidat, ncilat, ncinlv, ncietm, rabso,  abor1, &
                            & INbTypeNetcdf, NetConfig, NetcdfFileConfig, tref_ficobs, NSeviri, NSevSel

USE BATOR_DATETIME_MOD,ONLY : TDate, NewDate, AddDate, ReturnDateArray, VerifDate
USE NETCDF

IMPLICIT NONE
PRIVATE

PUBLIC :: ExpandNetcdfFile, PrefetchNetcdf

TYPE var
  integer(kind=jpim)                                   :: VarId   = -1
  integer(kind=jpim)                                   :: NDims   = 0
  integer, dimension(nf90_max_var_dims)                :: DimIds  = 0
<<<<<<< HEAD
  real(kind=jprb)                                      :: Scale   = 1._jprb
  real(kind=jprb)                                      :: Offset  = 0._jprb
  real(kind=jprb)                                      :: Missing = 0._jprb
  real(kind=jprb), dimension(:,:), pointer             :: Values => NULL()
=======
  real(kind=jprd)                                      :: Scale   = 1._jprd
  real(kind=jprd)                                      :: Offset  = 0._jprd
  real(kind=jprd)                                      :: Missing = 0._jprd
  real(kind=jprd), dimension(:,:), pointer             :: Values => NULL()
>>>>>>> mf-CY46T1_bf.02
END TYPE var

CONTAINS

!**************************************************************************************************
! Subroutine/Function | bator_PrefetchNetcdf
! Source Filename     | bator_decodnetcdf_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 24/07/2017
!--------------------------------------------------------------------------------------------------
! Description : 
!--------------------------------------------------------------------------------------------------
! Global Variables : 
!                    
!--------------------------------------------------------------------------------------------------
! History :
!         - 03/2017 Guillaume F. : 1.0 release version
!**************************************************************************************************
SUBROUTINE PrefetchNetcdf(kfic)
  integer(kind=jpim), intent(in) :: kfic
  integer(kind=jpim)             :: iret, i, k, inbloc, ncid, DimId, VarId, Dimlength, satid
  integer(kind=jpim)             :: NDim,NVar,NAtt
  integer(kind=jpim)             :: FoundAttributes,FoundDimensions,FoundVariables
  character(len=nf90_max_name)   :: sat
  character(len=17)              :: nomfic
<<<<<<< HEAD
  real(kind=jprb)                :: ZHOOK_HANDLE
=======
  real(kind=jprd)                :: ZHOOK_HANDLE
>>>>>>> mf-CY46T1_bf.02

  if (LHOOK) call DR_HOOK('PrefetchNetcdf',0,ZHOOK_HANDLE)

  write(nomfic,'(A,".",A)') trim(tref_ficobs(kfic)%format),trim(tref_ficobs(kfic)%nomfic)
  iret = nf90_open(path=trim(nomfic),ncid=ncid,mode=nf90_nowrite)
  if (iret == nf90_noerr) then
    i = 0

! control general attributes, variables and dimensions
    do while (.not.tref_ficobs(Kfic)%Valide .and. i < INbTypeNetcdf)
      i               = i + 1
      inbloc          = 1
      FoundAttributes = 0
      FoundDimensions = 0
      FoundVariables  = 0
      iret = nf90_inquire(ncid,NDim,NVar,NAtt)
      if (iret /= nf90_noerr) then 
        write(batout,'("** ERROR - BATOR : PrefetchNetCdf() cannot inquire file")')
      else
        tref_ficobs(Kfic)%Valide = .TRUE.
      endif

      if (tref_ficobs(Kfic)%Valide) then
        if (NAtt /= size(NetConfig(i)%GenAttrib) .or. &
            NDim /= size(NetConfig(i)%Dimension) .or. &
            NVar /= size(NetConfig(i)%Variable)) tref_ficobs(Kfic)%Valide = .FALSE.
      endif

      if (tref_ficobs(Kfic)%Valide) then
        do k=1, NAtt
          iret = nf90_inquire_attribute(ncid,nf90_global,NetConfig(i)%GenAttrib(k))
          if (iret == nf90_noerr) then
            FoundAttributes = FoundAttributes + 1
          else
            write(batout,'("** ERROR - BATOR : PrefetchNetCdf() cannot find ",A," attribute")') trim(NetConfig(i)%GenAttrib(k))
          endif
        enddo
         if (FoundAttributes /= NAtt) tref_ficobs(Kfic)%Valide = .FALSE.
      endif

      if (tref_ficobs(Kfic)%Valide) then
        do k=1, NDim
          iret = nf90_inq_dimid(ncid,NetConfig(i)%Dimension(k),DimId)
          if (iret == nf90_noerr) then
            iret = nf90_inquire_dimension(ncid,DimId,len=Dimlength)
            if (Dimlength > 0 .and. iret == nf90_noerr) then
              FoundDimensions = FoundDimensions + 1
              inbloc = inbloc * Dimlength
            endif
          endif
        enddo
         if (FoundDimensions /= NDim) tref_ficobs(Kfic)%Valide = .FALSE.
      endif
      
      if (tref_ficobs(Kfic)%Valide) then
        do k=1, NVar
          iret = nf90_inq_varid(ncid,NetConfig(i)%Variable(k),VarId)
          if (iret == nf90_noerr) then
            FoundVariables = FoundVariables + 1
          endif
        enddo
         if (FoundVariables /= NVar)  tref_ficobs(Kfic)%Valide = .FALSE.
      endif
    
      if (tref_ficobs(Kfic)%Valide) then
        tref_ficobs(Kfic)%type     = NetConfig(i)%ssensor
        tref_ficobs(Kfic)%Template = i
        select case(trim(NetConfig(i)%ssensor))
        case('seviri')
          iret = nf90_get_att(ncid,nf90_global,NetConfig(i)%GenAttrib(1),sat) ! GenAttrib(1) must be satid
          if (iret == nf90_noerr) then
            sat = trim(sat)
            read(sat,*) satid
            inbloc = inbloc / (NSeviri(satid)%saut * NSeviri(satid)%saut)
          endif
        end select
        inbloc                  = inbloc * tref_ficobs(kfic)%coobs
        tref_ficobs(kfic)%nbobs = inbloc
        tref_ficobs(kfic)%nbwag = inbloc * tref_ficobs(kfic)%nbwag
      endif
    enddo
    if (.not.tref_ficobs(Kfic)%Valide) then
      write(batout,'("** ERROR - BATOR : PrefetchNetCdf() file ",A," skipped because unknown")') trim(NomFic)
      tref_ficobs(Kfic)%NbWag  = 0
      tref_ficobs(Kfic)%IlWag  = 0
      tref_ficobs(Kfic)%IlSup  = 0
      inbloc                   = 0
    endif
    iret = nf90_close(ncid)
  else
    write(batout,'("** ERROR - BATOR : PrefetchNetCdf() file ",A," cannot be opened")') trim(NomFic)
    tref_ficobs(Kfic)%Valide = .FALSE.
  endif
      
if (LHOOK) call DR_HOOK('PrefetchNetcdf',1,ZHOOK_HANDLE)

END SUBROUTINE PrefetchNetcdf

!**************************************************************************************************
! Subroutine/Function | ExpandNetcdfFile
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 03/08/2015
!--------------------------------------------------------------------------------------------------
! Description : open NETCDF files and launch required decoding subroutine according to the sensor.
!--------------------------------------------------------------------------------------------------
! Global Variables : NetConfig (bator_module.F90)
!                    INbTypeNetcdf (bator_module.F90 - can be previously initialized via namelist)
!--------------------------------------------------------------------------------------------------
! History :
!         - 08/2015 Guillaume F. : 1.0 release version
!         - 07/2017 Guillaume F. : 1.1 updated version 
!**************************************************************************************************
subroutine ExpandNetcdfFile(filename,kobs,kw,kfic,TabSlots,err)

! 01 variables declaration
! ------------------------

  TYPE(TDate),dimension(:),intent(in) :: TabSlots
  character(len=*), intent(in)     :: filename
  integer(kind=jpim),intent(out)   :: err
  integer(kind=jpim),intent(inout) :: kobs
  integer(kind=jpim),intent(in)    :: kfic
  integer(kind=jpib),intent(inout) :: kw
  integer(kind=jpim)               :: iret, ncid
  integer(kind=jpim),dimension(50) :: iterr
<<<<<<< HEAD
  real(kind=jprb)                  :: zhook_handle
=======
  real(kind=jprd)                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  if (lhook) call dr_hook('ExpandNetcdfFile',0,zhook_handle)

  err          = 0
  iterr(:)     = 0

  iret = nf90_open(path=filename,ncid=ncid,mode=NF90_NOWRITE)
  if (iret /= nf90_noerr) call Abor1('ERR : lecnetcdf0  Pb ouverture ')

  select case (trim(tref_ficobs(Kfic)%type))
  case ('seviri')
      call Seviri(kobs,kw,ncid,NetConfig(tref_ficobs(kfic)%Template),TabSlots,iterr(:))
  end select
  iret = nf90_close(ncid)
  call PrintMessages(NetConfig(tref_ficobs(kfic)%Template)%ssensor,iterr)

  if (lhook) call dr_hook('ExpandNetcdfFile',1,zhook_handle)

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
!         - 08/2015 Guillaume F. : 1.0 release version
!**************************************************************************************************
SUBROUTINE PrintMessages(sensor,iterr)

  character(len=16),                 intent(in) :: sensor
  integer(kind=jpim), dimension(50), intent(in) :: iterr
<<<<<<< HEAD
  real(kind=jprb)                               :: zhook_handle
=======
  real(kind=jprd)                               :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  if (lhook) call dr_hook('PrintMessages',0,zhook_handle)

  select case (sensor)
  case ('seviri')
    if (iterr(1) > 0) write(batout,'(5X,"WARNING - bad value for time :",15X,I9)') iterr(1)
    if (iterr(2) > 0) write(batout,'(5X,"WARNING - Incorrect date found :",13X,I9)') iterr(2)
    if (iterr(3) > 0) write(batout,'(5X,"WARNING - general attribute not in dataset :",1X,I9)') iterr(3)
    if (iterr(4) > 0) write(batout,'(5X,"WARNING - variable not in dataset :",9X,I9)') iterr(4)
    if (iterr(5) > 0) write(batout,'(5X,"WARNING - Incorrect Lat/lon :",15X,I9)') iterr(5)
    if (iterr(6) > 0) write(batout,'(5X,"values outside [100,500] :",18X,I9)') iterr(6)
    if (iterr(7) > 0) write(batout,'("** WARNING - BATOR : file skipped.")')
<<<<<<< HEAD
=======
    if (iterr(8) > 0) write(batout,'(5X,"WARNING - Sat zenith angle >75 :",13X,I9)') iterr(8)
>>>>>>> mf-CY46T1_bf.02
  case default
  end select

  if (lhook) call dr_hook('PrintMessages',1,zhook_handle)

END SUBROUTINE PrintMessages

!**************************************************************************************************
! Subroutine/Function | PrintSatSel
! Source Filename     | bator_decodnetcdf_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 11/08/2015
!--------------------------------------------------------------------------------------------------
! Description : impression des parametres de selection des observations de la structure nsatobsel.
!--------------------------------------------------------------------------------------------------
! History :
!         - 08/2017 Guillaume F. : 1.0 release version
!**************************************************************************************************
SUBROUTINE PrintSatSel(struct,sid,iret)

  TYPE(NSevSel),intent(inout)      :: struct
  integer(kind=jpim),intent(inout) :: iret
  integer(kind=jpim),intent(in)    :: sid
  integer(kind=jpim)               :: i
<<<<<<< HEAD
  real(kind=jprb)                  :: zhook_handle
=======
  real(kind=jprd)                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  if (lhook) call Dr_Hook('PrintSatSel',0,zhook_handle)

  iret = 0

  if (struct%LPrint) then
    write(batout,'("*** Selection des observations pour SID ",I4)') sid
    write(batout,'("  - Selection en Fov & Scanline     : 1/",I4)') struct%saut

    if (struct%NbChannels <= 0) then
      write(batout,*) "    - WARNING : Aucun canal n'est selectionne."
      iret = 1
    else
      if (count(struct%NamChannels /= '') /= struct%NbChannels .or. &
        & count(struct%Channels > 0) /= struct%NbChannels) then
        write(batout,*) "    - WARNING : Incoherence dans namelist NSEVIRI."
        iret = 1
      else
        write(batout,*) " - liste des canaux : "
        do i=1,struct%NbChannels
          write(batout,'("    channel ",i4," is ",A)') struct%Channels(i),trim(struct%NamChannels(i))
        enddo
      endif
    endif
      
    struct%LPrint = .FALSE.
  endif

  if (lhook) call Dr_Hook('PrintSatSel',1,zhook_handle)

END SUBROUTINE PrintSatSel

!**************************************************************************************************
! Subroutine/Function | GetVariableAtt
! Source Filename     | bator_decodnetcdf_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 31/08/2015
!--------------------------------------------------------------------------------------------------
! Description : recupere les attributs scale_factor, add_offset, _FillValues, en fonction de typef.
!--------------------------------------------------------------------------------------------------
! History :
!         - 08/2015 Guillaume F. : 1.0 release version
!**************************************************************************************************
SUBROUTINE GetVariableAtt(ncid,variable,typef)

  TYPE(var),intent(inout)          :: variable
  integer(kind=jpim),intent(in)    :: typef,ncid
  integer(kind=jpim)               :: iret
<<<<<<< HEAD
  real(kind=jprb)                  :: tampon
  real(kind=jprb)                  :: zhook_handle
=======
  real(kind=jprd)                  :: tampon
  real(kind=jprd)                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  if (lhook) call Dr_Hook('GetVariableAtt',0,zhook_handle)

  iret = 0

  iret = nf90_get_att(ncid,Variable%VarId,'scale_factor',tampon)
  if (iret == nf90_noerr) Variable%scale = tampon
  iret = nf90_get_att(ncid,Variable%VarId,'add_offset',tampon)
  if (iret == nf90_noerr) Variable%offset = tampon
  iret = nf90_get_att(ncid,Variable%VarId,'_FillValue',tampon)
  if (iret == nf90_noerr) then
    Variable%missing = tampon
  else
    select case (typef)
    case(NF90_BYTE)
      Variable%missing = NF90_FILL_BYTE
!    case(NF90_CHAR)
!      Variable%missing = NF90_FILL_CHAR
    case(NF90_SHORT)
      Variable%missing = NF90_FILL_SHORT
    case(NF90_INT)
      Variable%missing = NF90_FILL_INT
    case(NF90_FLOAT)
      Variable%missing = NF90_FILL_FLOAT
    case(NF90_DOUBLE)
      Variable%missing = NF90_FILL_DOUBLE
    end select
  endif

  if (lhook) call Dr_Hook('GetVariableAtt',1,zhook_handle)

END SUBROUTINE GetVariableAtt

!**************************************************************************************************
! Subroutine/Function | Seviri
! Source Filename     | bator_decodnetcdf_mod.F90
! Author              | F. GUILLAUME
! Creation Date       | 03/08/2015
!--------------------------------------------------------------------------------------------------
! Description : decodage des donnees SEVIRI
!--------------------------------------------------------------------------------------------------
! History :
!         - 08/2015 Guillaume F. : 1.0 release version
!         - 08/2017 Guillaume F. : update to deal with new SEVIRI product
!**************************************************************************************************
SUBROUTINE Seviri(kobs,kw,ncid,NetConfig,TabSlots,iterr)

  TYPE(TDate),dimension(:),intent(in)                    :: TabSlots
  integer(kind=jpim), intent(inout)                      :: kobs
  integer(kind=jpib), intent(inout)                      :: kw
  integer(kind=jpim), intent(in)                         :: ncid
  TYPE(NetcdfFileConfig), intent(in)                     :: NetConfig
  integer(kind=jpim), dimension(50), intent(inout)       :: iterr
  character(len=256)                                     :: cl_error
  character(len=nf90_max_name)                           :: SatidAtt
  character(len=8)                                       :: NcmlVers, NwcSafVers
  integer(kind=jpim)                                     :: iobs0, i, j, k, sid, typef
  integer(kind=jpim)                                     :: iret, iretalloc
  integer(kind=jpim) ,dimension(6)                       :: t_date
  integer, dimension(nf90_max_var_dims)                  :: Length
  integer(kind=jpim),dimension(:,:),allocatable          :: inputCtQ, OutputCtQ
  TYPE(TDATE)                                            :: ObsDate
  LOGICAL                                                :: VarOK = .FALSE., ChanOK = .FALSE., GattOK = .FALSE.
  LOGICAL                                                :: DatOK = .FALSE.
<<<<<<< HEAD
  real(kind=jprb)                                        :: DateOffset, tampon
  real(kind=jprb)                                        :: zhook_handle
=======
  real(kind=jprd)                                        :: DateOffset, tampon
  real(kind=jprd)                                        :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  
  TYPE canaux
    TYPE(var), pointer                                   :: p => NULL()
  END TYPE canaux
  TYPE(canaux), dimension(:),allocatable                 :: channels

  TYPE(var) ,dimension(size(NetConfig%Variable)), target :: TVar
  TYPE(var), pointer                                     :: Time => NULL()
  TYPE(var), pointer                                     :: Lat => NULL()
  TYPE(var), pointer                                     :: Lon => NULL()
  TYPE(var), pointer                                     :: SatAzimuth => NULL()
  TYPE(var), pointer                                     :: SatZenith => NULL()
<<<<<<< HEAD
=======
  TYPE(var), pointer                                     :: SolAzimuth => NULL()
  TYPE(var), pointer                                     :: SolZenith => NULL()
>>>>>>> mf-CY46T1_bf.02
  TYPE(var), pointer                                     :: CTP => NULL()
  TYPE(var), pointer                                     :: CT => NULL()
  TYPE(var), pointer                                     :: CTPQ => NULL()
  TYPE(var), pointer                                     :: CTQ => NULL()

  if (lhook) call dr_hook('Seviri',0,zhook_handle)
  
  do i=1, size(NetConfig%GenAttrib)
    iret = nf90_get_att(ncid,nf90_global,NetConfig%GenAttrib(i),SatidAtt)
    if (iret /= nf90_noerr) then
      iterr(3)  = iterr(3) + 1
    else
      select case(NetConfig%GenAttrib(i))
      case('satid')
        SatidAtt = trim(SatidAtt)
        read(SatidAtt,*) sid
        call PrintSatSel(NSeviri(sid),sid,iret)
        if (iret == 0) then
          GattOK = .TRUE.
          allocate(channels(nseviri(sid)%NbChannels))
        endif
      end select
    endif
  enddo

! checks listed variables in param.cfg, gets attributes and values, and maps pointers
  if (GattOK) then
    do i=1, size(TVar)
      iret = nf90_inq_varid(ncid,NetConfig%Variable(i),Tvar(i)%VarId)
      if (iret /= nf90_noerr) then
        iterr(4)  = iterr(4) + 1
      else
        if (NetConfig%Variable(i) == NSeviri(sid)%NamTime) then
          call GetVariable(ncid,Tvar(i))
          Time => TVar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamLat) then
          call GetVariable(ncid,Tvar(i))
          Lat => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamLon) then
          call GetVariable(ncid,Tvar(i))
          Lon => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamSatAzimuth) then
          call GetVariable(ncid,Tvar(i))
          SatAzimuth => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamSatZenith) then
          call GetVariable(ncid,Tvar(i))
          SatZenith => Tvar(i)
<<<<<<< HEAD
=======
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamSolAzimuth) then
          call GetVariable(ncid,Tvar(i))
          SolAzimuth => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamSolZenith) then
          call GetVariable(ncid,Tvar(i))
          SolZenith => Tvar(i)
>>>>>>> mf-CY46T1_bf.02
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamCT) then
          call GetVariable(ncid,Tvar(i))
          CT => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamCTQ) then
          call GetVariable(ncid,Tvar(i))
          CTQ => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamCTP) then
          call GetVariable(ncid,Tvar(i))
          CTP => Tvar(i)
        elseif (NetConfig%Variable(i) == NSeviri(sid)%NamCTPQ) then
          call GetVariable(ncid,Tvar(i))
          CTPQ => Tvar(i)
        elseif (any(NSeviri(sid)%NamChannels == NetConfig%Variable(i))) then
          do k=1, NSeviri(sid)%NbChannels
            if (NetConfig%Variable(i) == NSeviri(sid)%NamChannels(k)) then
              call GetVariable(ncid,Tvar(i))
              Channels(k)%p => Tvar(i)
            endif
          enddo
        endif
      endif
    enddo
    VarOK = (associated(Time) .and. associated(Lat) .and. associated(Lon) &
           & .and. associated(SatAzimuth) .and. associated(SatZenith) .and. associated(CTP) &
           & .and. associated(CT) .and. associated(CTPQ) .and. associated(CTQ))
    do i=1, size(channels)
      ChanOK = (associated(channels(i)%p))
      if (.not. ChanOK) exit
    enddo
  endif

  if (VarOK .and. ChanOK) then
    iret = nf90_get_att(ncid,nf90_global,trim(NSeviri(sid)%NcmlName),NcmlVers)
    iret = nf90_get_att(ncid,nf90_global,trim(NSeviri(sid)%NwcSafName),NwcSafVers)
    select case (trim(NcmlVers)//':'//trim(NwcSafVers))
<<<<<<< HEAD
    case('2.2:3.0')
      where(nint(CT%values) == 14) CT%values = 18._jprb
      where(nint(CT%values) == 15) CT%values = 18._jprb
      where(nint(CT%values) == 13) CT%values = 17._jprb
      where(nint(CT%values) == 12) CT%values = 16._jprb
      where(nint(CT%values) == 11) CT%values = 15._jprb
      where(nint(CT%values) == 10) CT%values = 19._jprb
      where(nint(CT%values) ==  9) CT%values = 14._jprb
      where(nint(CT%values) ==  8) CT%values = 12._jprb
      where(nint(CT%values) ==  7) CT%values = 10._jprb
      where(nint(CT%values) ==  6) CT%values =  8._jprb
      where(nint(CT%values) ==  5) CT%values =  6._jprb
=======
    case('1.2:3.0')
    case('2.2:3.0')
      where(CT%values == rabsi)    CT%values =255._jprd ! compatible gfortran
      where(nint(CT%values) == 14) CT%values = 18._jprd
      where(nint(CT%values) == 15) CT%values = 18._jprd
      where(nint(CT%values) == 13) CT%values = 17._jprd
      where(nint(CT%values) == 12) CT%values = 16._jprd
      where(nint(CT%values) == 11) CT%values = 15._jprd
      where(nint(CT%values) == 10) CT%values = 19._jprd
      where(nint(CT%values) ==  9) CT%values = 14._jprd
      where(nint(CT%values) ==  8) CT%values = 12._jprd
      where(nint(CT%values) ==  7) CT%values = 10._jprd
      where(nint(CT%values) ==  6) CT%values =  8._jprd
      where(nint(CT%values) ==  5) CT%values =  6._jprd
      where(CT%values == 255._jprd)    CT%values = rabsi ! compatible gfortran
>>>>>>> mf-CY46T1_bf.02
      allocate (InputCtQ(size(CTQ%Values,1),size(CTQ%Values,2)),STAT=iretalloc)
      allocate (OutputCtQ(size(CTQ%Values,1),size(CTQ%Values,2)),STAT=iretalloc)
      OutputCtQ = 0
      InputCtq = ibits(nint(CTQ%values),3,3)
      where(InputCtq == 3) InputCtQ = 2
      where(InputCtQ == 4) InputCtQ = 3
      call mvbits(InputCtQ,0,2,OutputCtQ,7)
      CTQ%Values = OutputCtQ
      deallocate(InputCtQ)
      deallocate(OutputCtQ)
    case('2.2:2.2')
    case default
      write(batout,'("** WARNING - BATOR : ncml & nwc_saf versions unkwown.")')
      ChanOK = .FALSE.
    end select

! compute the observational date from dataset
    ObsDate = NewDate((/1970,01,01,0,0,0/))
    if (Time%values(1,1) == Time%missing) then
      iterr(1)  = iterr(1) + 1
    endif
    Time%values(1,1) = Time%values(1,1)*Time%scale+Time%offset
    ObsDate          = AddDate(ObsDate,nint(Time%values(1,1),kind=jpib))
    t_date           = ReturnDateArray(ObsDate)
    if (.not. verifDate(t_date(:),TabSlots)) then
      iterr(2)  = iterr(2) + 1
    else
      DatOK = .TRUE.
    endif
  endif
  
  if (VarOK .and. ChanOK .and. DatOK) then
    iobs0 = kobs
    fov : do i= NSeviri(sid)%saut, size(Lat%values,1), NSeviri(sid)%saut   !nx
      scl : do j= NSeviri(sid)%saut, size(Lat%values,2), NSeviri(sid)%saut !ny

! --- controle lat/lon
<<<<<<< HEAD
        if (abs(lat%values(i,j)) > 90._jprb .or. abs(lon%values(i,j)) > 180._jprb) then
=======
        if (abs(lat%values(i,j)) > 90._jprd .or. abs(lon%values(i,j)) > 180._jprd) then
>>>>>>> mf-CY46T1_bf.02
          iterr(5) = iterr(5) + 1
          CYCLE scl
        endif

! --- controle valeur 
        do k=1, size(channels)
<<<<<<< HEAD
          if (channels(k)%p%values(i,j) < 100._jprb .or. channels(k)%p%values(i,j) > 500._jprb) then
=======
          if (channels(k)%p%values(i,j) < 100._jprd .or. channels(k)%p%values(i,j) > 500._jprd) then
>>>>>>> mf-CY46T1_bf.02
            iterr(6) = iterr(6) + 1
            CYCLE scl
          endif
        enddo
<<<<<<< HEAD
=======

! --- controle SatZenith
        if (SatZenith%values(i,j) > 75.0_jprd) then
          iterr(8) = iterr(8) + 1
          CYCLE scl
        endif

>>>>>>> mf-CY46T1_bf.02

        kobs = kobs + 1

        write(CLSID(kobs),'(5x,I3.3)') sid

        ZENT(kobs,NCIOTP) = NSATEM                                  ! Observation type (SATEM)
        ZENT(kobs,NCIRFL) = 11111
        ZENT(kobs,NCIOCH) = 211*1000+NGTHRB
        ZENT(kobs,NCIALT) = 36000000                                ! Altitude of the measurements
        ZENT(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3) ! YYYYMMDD
        ZENT(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6) ! HHmm
        ZENT(kobs,NCILAT) = lat%values(i,j)                         ! Latitude
        ZENT(kobs,NCILON) = lon%values(i,j)                         ! Longitude
        ZENT(kobs,NCINLV) = NSeviri(sid)%NbChannels                 ! Channels number
<<<<<<< HEAD
        ZENTSUP(kobs,1)   = 29                                      ! SEVIRI sensor number (MDBSSIA)
=======
        ZENTSUP(kobs,1)   = NSeviri(sid)%Sensor                     ! SEVIRI sensor number (MDBSSIA)
>>>>>>> mf-CY46T1_bf.02
        ZENTSUP(kobs,2)   = j/NSeviri(sid)%saut                     ! Scan line (MDB_SCANLINE_AT_RADIANCE)
        ZENTSUP(kobs,3)   = i/NSeviri(sid)%saut                     ! Field of view (MDB_SCANPOS_AT_RADIANCE)
        ZENTSUP(kobs,4)   = CT%values(i,j)                          ! Cloud type (MDBCLDNE_1)
        ZENTSUP(kobs,6)   = SatZenith%values(i,j)                   ! Zenithal angle (MDBSAZA)
        ZENTSUP(kobs,7)   = SatAzimuth%values(i,j)                  ! Azimuthal angle (MDBSABA)
        ZENTSUP(kobs,8)   = CTQ%values(i,j)                         ! Cloud type QF (MDBCLDNE_2)
<<<<<<< HEAD
        ZENTSUP(kobs,9)   = SatZenith%values(i,j)                   ! Solar zenith (MDBSOZA)
        ZENTSUP(kobs,10)  = SatAzimuth%values(i,j)                  ! Solar azimuth (MDBSOBA)
=======
        if (associated(SolZenith) .and. associated(SolAzimuth)) then
          ZENTSUP(kobs,9)   = SolZenith%values(i,j)                   ! Solar zenith (MDBSOZA)
          ZENTSUP(kobs,10)  = SolAzimuth%values(i,j)                  ! Solar azimuth (MDBSOBA)
        else
          ZENTSUP(kobs,9)   = SatZenith%values(i,j)                   ! Solar zenith (MDBSOZA)
          ZENTSUP(kobs,10)  = SatAzimuth%values(i,j)                  ! Solar azimuth (MDBSOBA)
        endif
>>>>>>> mf-CY46T1_bf.02
        ZENTSUP(kobs,11)  = CTP%values(i,j)                         ! Cloud Top Pressure (MDBCLDTOP_1)
        ZENTSUP(kobs,12)  = CTPQ%values(i,j)                        ! Cloud Top Pressure QF (MDBCLDTOP_2)

        do k=1,size(channels)
          kw           = kw + 1
          ZWAGON(kw,1) = Varno%rawbt
          ZWAGON(kw,2) = NSeviri(sid)%Channels(k)                   ! mappage du num. de canal
          ZWAGON(kw,4) = channels(k)%p%values(i,j)
          ZWAGON(kw,5) = 32783
        enddo
      enddo scl
    enddo fov
  else
    iterr(7)  = iterr(7) + 1
  endif

<<<<<<< HEAD
  nullify(time, lat, lon, SatZenith, SatAzimuth, CTP, CT, CTPQ, CTQ)
  do i=1, NetConfig%NbChannels
=======
  if (associated(SolZenith)) nullify(SolZenith)
  if (associated(SolAzimuth)) nullify(SolAzimuth)
  nullify(time, lat, lon, SatZenith, SatAzimuth, CTP, CT, CTPQ, CTQ)
  do i=1, nseviri(sid)%NbChannels
>>>>>>> mf-CY46T1_bf.02
    nullify(channels(i)%p)
  enddo
  deallocate(channels)
  do i=1,size(TVar)
    if (associated(TVar(i)%values)) deallocate(TVar(i)%values)
  enddo
  iret = nf90_close(ncid)

  if (lhook) call dr_hook('Seviri',1,zhook_handle)

END SUBROUTINE Seviri

!**************************************************************************************************
! Subroutine/Function | GetVariable
! Source Filename     | bator_decodenetcdf_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 28/08/2017
!--------------------------------------------------------------------------------------------------
! Description : recupere les valeurs d'une variable.
!--------------------------------------------------------------------------------------------------
! History :
!         - 08/2017 Guillaume F. : 1.0 release version
!**************************************************************************************************
subroutine GetVariable(ncid,Tvar)

  integer(kind=jpim), intent(in)        :: ncid
  TYPE(var), intent(inout)              :: Tvar
  integer(kind=jpim)                    :: iret, iretalloc, j
  integer, dimension(nf90_max_var_dims) :: Length
  character(len=256)                    :: cl_error
  integer(kind=jpim)                    :: typef
<<<<<<< HEAD
  real(kind=jprb)                       :: zhook_handle
=======
  real(kind=jprd)                       :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  if (lhook) call dr_hook('GetVariable',0,zhook_handle)
  
  iret = nf90_inquire_variable(ncid,TVar%VarId,ndims=TVar%NDims,xtype=typef)
  if (TVar%NDims /= 0) then
    iret = nf90_inquire_variable(ncid,TVar%VarId,dimids=TVar%DimIds(:TVar%NDims))
    do j=1, TVar%NDims
      iret = nf90_inquire_dimension(ncid,TVar%DimIds(j),len=Length(j))
    enddo
<<<<<<< HEAD
!    write(batout,'("dimensions du tableau : ",I5.5," x ",I5.5)') Length(1),Length(2)
=======
>>>>>>> mf-CY46T1_bf.02
    allocate(TVar%values(length(1),length(2)),STAT=iretalloc)
    if (iretalloc /=0) then
      write(cl_error,'("** ERROR : Seviri() cannot allocate Tvar%values")')
      call Abor1(cl_error)
    endif
    iret = nf90_get_var(ncid,TVar%VarId,TVar%values(:,:))
    if (iret /= nf90_noerr) then
      write(cl_error,'("** ERROR : Seviri() cannot read values.")')
      call Abor1(cl_error)
    endif
  else
    allocate(TVar%values(1,2),STAT=iretalloc)
    if (iretalloc /=0) then
      write(cl_error,'("** ERROR : Seviri() cannot allocate Tvar%values")')
      call Abor1(cl_error)
    endif
    iret = nf90_get_var(ncid,TVar%VarId,TVar%values(:,:))
    if (iret /= nf90_noerr) then
      write(cl_error,'("** ERROR : Seviri() cannot read values.")')
      call Abor1(cl_error)
    endif
  endif
  call GetVariableAtt(ncid,TVar,typef)
  if (associated(Tvar%values)) then
<<<<<<< HEAD
    where (TVar%values(:,:) /= TVar%missing) TVar%values(:,:) = TVar%values(:,:)*TVar%scale+TVar%offset
    where (Tvar%values(:,:) == TVar%missing) TVar%values(:,:) = rabsi
=======
    where (Tvar%values(:,:) == TVar%missing) TVar%values(:,:) = rabsi
    where (TVar%values(:,:) /= rabsi) TVar%values(:,:) = TVar%values(:,:)*TVar%scale+TVar%offset
>>>>>>> mf-CY46T1_bf.02
  endif

  if (lhook) call dr_hook('GetVariable',1,zhook_handle)

end subroutine GetVariable

END MODULE BATOR_DECODNETCDF_MOD

