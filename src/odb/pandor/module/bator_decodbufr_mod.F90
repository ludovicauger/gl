MODULE BATOR_DECODBUFR_MOD

!**************************************************************************************************
! Source Filename  | bator_decodbufr_mod.F90
! Author           | D. PUECH (CNRM/GMAP/AAD)
! Creation Date    |
!--------------------------------------------------------------------------------------------------
! Description : decoding BUFR files module
!--------------------------------------------------------------------------------------------------
! Subroutines :
!              ExpandBufrFile
!              PrintMessages
!              ControlBufrType
!              print_satsel
!              print_satsid
!              print_satsens
!              print_satsurf
!              SelSclAndFov
!              SelChannels
!              Airs_Amsua
!              Hirs
!              Amsub
!              Amsua
!              Airs
!              Geowind
!              Sev
!              Qscat
!              Kuscat (previously oscat)
!              Gpsro
!              Ssmi
!              Ersuwi
!              Ascat
!              bator_lbufr_radar
!              Iasi
!              Ssmis
!              Aeolus
!              Synop_1 
!              Synop_2
!              Synop_3
!              Synop_4
!              Synop_5
!              Synop_6
!              Synop_7
!              Synop  common code for synop
!              Modes (mode-s)
!              Acar    
!              Amdar   
!              Amdaromm   
!              Airep   
!              bathy
!              BuoyOmm
!              gpssol
!              tesac
!              europrofil 
!              profiler 
!              Ew
!              Foew
!              Foqs
!              Post_Gpssol
!              Post_Atms
!              Post_Amsub
!              Post_Saphir
!              Post_Ssmis
!              Atms
!              Temp                  --> temp template 309052
!              TempDrop              --> tempdrop template 309053 (to be validated with data)
!              PilotPa               --> pilot template 309050
!              PilotM                --> pilot template 309051
!              Radiosondage          --> common pretreatment code for Temp and Pilot
!              Post_Radiosondage1    --> vertical sounding implementation
!              Post_Radiosondage2    --> splitted vertical sounding implementation
!              Post_Radiosondage3    --> trajectory implementation
!              Metar (en cours d'implementation)
!              Cris
!              Gmi (DRAFT)
!              DriftBuoy
!              Moored
<<<<<<< HEAD
!              Mwri (TEST)
#ifdef OLDBUFR
!              Synop_old             --> WMO template 307005
!              Buoy_old              --> WMO template 308003
!              Amdar_old             --> WMO template 311001
!              Temp_old              --> WMO template 309007
!              Temps_old             --> WMO template 309196
#endif
!**************************************************************************************************

USE PARKIND1, ONLY       : jpim , jprb, jpib, jprd
USE PARERSCA, ONLY       : JPANT, JPACELL ,JPACELL_HR, JPOOCEANSAT2, JPOSCATSAT1, JPHHY2A, JPRISS
USE YOMHOOK , ONLY       : lhook, Dr_Hook
USE YOMCOCTP, ONLY       : NSCATT ,NSCAT5 ,NSCATTSQ ,NSCAT5SQ ,NSCAT2 ,NSCAT2SQ ,NSCAT3 ,NSCAT3SQ,&
                         & NSCAT6 ,NSCAT6SQ,&
                         & NSYNOP, NSRSCD, NATSCD, NSYRCD, NRADOH, NPGPS, NBLSCD, NBSSCD,&
                         & NAIREP, NMDEHS, NACARS, NAMDAR, NAIRCD,&
                         & NDRIBU, NBUOYD, NBUOYM, NBATHY, NTESAC, NDRBCD,&
                         & NPILOT, NEWPPCD, NWPPCD, NLDPCD, NSHPCD, NMBPLT, NDWLPCD,&
                         & NTEMP , NLDTCD, NSHTCD, NMBTMP, NTDROP,&
                         & NLBTEM, NSBTEM, NDBTEM,&
=======
!              Mwri
! TEMPORARY UPDATE FOR HIRLAM NEEDS :
!              Temptac               --> temp template 309007
!              Tempstac              --> temp template 309196
!              PilotTac              --> pilot template 301001
!              RadiosondageTac       --> common pretreatment code duplication
!              Buoytac               --> temp template 308003
!              Synop_8
!              SynopTac              --> common pretreatment code duplication
!**************************************************************************************************

USE PARKIND1, ONLY       : jpim , jprd, jpib
USE PARERSCA, ONLY       : JPANT, JPACELL ,JPACELL_HR, JPOOCEANSAT2, JPOSCATSAT1, JPHHY2A, JPRISS,&
                         & JPOOCEANSAT3, JPHHY2B
USE YOMHOOK , ONLY       : lhook, Dr_Hook
USE YOMCOCTP, ONLY       : NSCATT ,NSCAT5 ,NSCATTSQ ,NSCAT5SQ ,NSCAT2 ,NSCAT2SQ ,NSCAT3 ,NSCAT3SQ,&
                         & NSCAT6 ,NSCAT6SQ,&
                         & NSYNOP, NSRSCD, NATSCD, NSYRCD, NRADOH, NPGPS,&
                         & NAIREP, NMDEHS, NACARS, NAMDAR, NAIRCD,&
                         & NDRIBU, NBATHY, NTESAC, NDRBCD,&
                         & NPILOT, NEWPPCD, NWPPCD, NLDPCD, NSHPCD, NMBPLT, NDWLPCD,&
                         & NTEMP, NLDTCD, NSHTCD, NMBTMP, NTDROP, &
>>>>>>> mf-CY46T1_bf.02
                         & NSATEM, NGTHRB, NSATOB, NSTB87, NLIMB, NGPSRO, NRADAR, NRADA1
USE VARNO_MODULE, ONLY   : Varno
USE YOMOBS, ONLY         : LMKCMARPL
USE YOMERSCA, ONLY       : XLFRMAX ,ASCAT_XYGRID
USE YOMCST
USE BUFR_MOD
USE BATOR_MODULE, ONLY   : ts_ssmi, ts_amsua, ts_amsub, ts_iasi, ts_hirs, ts_ssmis, ts_airs, ts_seviri,&
                         & satobssel,satobssid,satobssens,satobssurf, ts_geowind, nmxsur, ts_atms, ts_cris, &
                         & batout, rabsi, zent, nciotp, ncirfl, ncioch, clsid, ts_mwri, s_amsub, &
                         & ncialt, ncilon, ncidat, zentsup, zwagon, ncietm, &
                         & ncilat, ncirln, ncinlv, rabso, ncilet, ncivnm, ncippp, nciprl, ncivar, nciflg, &
                         & ncistd, jpxrads, tref_radar, tref_ficobs, &
                         & INbTypeBufr, tconfig, TS_Gpssol,INbAllowedGpssol,GpssolMethod, &
<<<<<<< HEAD
                         & SynopPsMethod, &
=======
>>>>>>> mf-CY46T1_bf.02
                         & nabso, radians, nulout,zsampl_radar,abor1,inbslot,&
                         & bufrfileconfig, NScaWSolMax_DcdAscat,NReadMode_SatobFreq,LSCAT_REORDER, &
                         & naeolus_channel, naeolus_profile, naeolus_class_2b, naeolus_spectrometer, &
                         & naeolus_tripod_corr, naeolus_frequency_step, naeolus_variable, &
                         & aeolus_hdr, aeolus_hdr_cal, aeolus_1b, aeolus_2b, aeolus_auxmet, &
                         & aeolus_errstat, aeolus_body, aeolus_sat, &
                         & idx_aeolus_hdr, idx_aeolus_hdr_cal, &
                         & idx_aeolus_1b, idx_aeolus_2b, idx_aeolus_auxmet, &
                         & llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3, NbGpsroMaxLevels, &
                         & NbTempMaxLevels, TempSondOrTraj, TempSondSplit, &
                         & SATMINALTI,NFREQVERT_TPHR, NbMinLevelHr, ElimTemp0, ElimPilot0, LPacome, &
                         & Origine, ts_gmi, &
                         & LATMS_MANDATORY_AVG, LSSMIS_MANDATORY_AVG, &
                         & LAMSUB_MANDATORY_AVG, LSAPHIR_MANDATORY_AVG, NMxSat

USE BATOR_UTIL_MOD, ONLY : BATOR_FILTER_RADAR, BATOR_RADAR_WIND_CLEANER, &
                         & UVCOM
USE BATOR_RAD_POSTPROC_MOD, ONLY : AvgMaskDef, PrintAvgMask, ReadAvgMask, &
                                 & FreeAvgMask, RadAvgBodies, CalcSolarZenith

USE BATOR_DATETIME_MOD, ONLY : TDate,AddDate,ReturnDateArray,DiffDate,NewDate,VerifDate
USE height_conv, only: geom_to_geop

IMPLICIT NONE
PRIVATE

PUBLIC :: ExpandBufrFile

INTERFACE PrintSelect
  MODULE PROCEDURE Print_Satsel
  MODULE PROCEDURE Print_Satsid
  MODULE PROCEDURE Print_Satsens
  MODULE PROCEDURE Print_Satsurf
END INTERFACE PrintSelect

! -- structures for TempOMM bufr files
TYPE Header
  INTEGER(KIND=jpim) :: TypeMessage
  INTEGER(KIND=jpim) :: STypeMessage
  INTEGER(KIND=jpim) :: Ammendement
  INTEGER(KIND=jpim) :: NbLevels
  INTEGER(KIND=jpim) :: Radiosonde
  REAL(KIND=jprd)    :: Date
  REAL(KIND=jprd)    :: Heure
  CHARACTER(LEN=8)   :: identifiant
  REAL(KIND=jprd)    :: altitude
  REAL(KIND=jprd)    :: latitude
  REAL(KIND=jprd)    :: longitude
  REAL(KIND=jprd)    :: Tmer
  INTEGER(KIND=jpim) :: FcqInfo    ! pour fcqodb
END TYPE Header

TYPE Body
  REAL(KIND=jprd)    :: NivPress
  REAL(KIND=jprd)    :: Geopo
  REAL(KIND=jprd)    :: T2m
  REAL(KIND=jprd)    :: Td
  REAL(KIND=jprd)    :: DeltaLat
  REAL(KIND=jprd)    :: DeltaLon
  REAL(KIND=jprd)    :: DeltaTime
  REAL(KIND=jprd)    :: dd
  REAL(KIND=jprd)    :: ff
  REAL(KIND=jprd)    :: Flag
END TYPE Body

TYPE TempOmm
  TYPE(Header)                      :: Head
  TYPE(Body), DIMENSION(:), POINTER :: Bodies => NULL()
END TYPE TempOmm
! -- end of structures for TempOmm


#include "sortscatidx.intfb.h"

CONTAINS

!**************************************************************************************************
! Subroutine/Function | ExpandBufrFile
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 12/08/2009
!--------------------------------------------------------------------------------------------------
! Description : open and expand BUFR files using libbufr library and launch decoding subroutine
!               according to the sensor.
!               err         : (not used yet !) 0 all is OK
!                            -1 end of file reached
!
!--------------------------------------------------------------------------------------------------
! Global Variables : tconfig (bator_module.F90)
!                    INbTypeBufr (bator_module.F90 - can be previously initialized via namelist)
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : call to ABOR1() instead using STOP
!           08/07/2010 F. Guillaume       : call to ControlBufrTypeBUFR changed
!           19/07/2010 F. Guillaume       : switch to the suitable decoding subroutine
!           16/02/2011 F. Guillaume       : bugfix for radar data.
!           31/03/2011 F. Guillaume       : add several subroutines' calls
!           08/02/2012 F. Guillaume       : add atms subroutine call
!           20/02/2012 F. Guillaume       : add TempOmm's templates subroutine call
!           02/10/2012 V. GUIDARD         : add Cris subroutine call
!           14/10/2013 LF. Meunier        : add ATMS, AMSUB and SSMIS averaging
!           02/12/2013 F. Guillaume       : change AMDAR & AIREP subroutine call
!           29/01/2015 LF. Meunier        : add SAPHIR averaging
!           26/09/2018 F. Duruisseau      ! add POST_BAY call to extend data storage for BAYRAD
!**************************************************************************************************
SUBROUTINE ExpandBufrFile(filename,kobs,kw,kfic,TabSlots,err)

! 01 variables declaration
! ------------------------

  CHARACTER(LEN=*), INTENT(IN)     :: filename
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  CHARACTER(LEN=256)               :: cl_error
  INTEGER(KIND=jpim),INTENT(OUT)   :: err
  INTEGER(KIND=jpim),INTENT(INOUT) :: kobs
  INTEGER(KIND=jpim),INTENT(IN)    :: kfic
  INTEGER(KIND=jpib),INTENT(INOUT) :: kw
  INTEGER(KIND=jpim),DIMENSION(50) :: iterr
  INTEGER(KIND=jpim)               :: kpreviousobs,FicNumber
  INTEGER(KIND=jpib)               :: kpreviousw
  INTEGER(KIND=jpim)               :: iret, iword, nulbufr, kel, kerrcount, kerrtype, NoConfig
  INTEGER(KIND=jpim)               :: inum_sat, j
  REAL(KIND=jprd)                  :: zhook_handle

  err          = 0
  iret         = 0
  kerrcount    = 0
  kerrtype     = 0
  iterr(:)     = 0
  kpreviousobs = kobs
  kpreviousw   = kw
  NoConfig     = 1
  FicNumber    = 0

  IF (lhook) CALL dr_hook('ExpandBufrFile',0,zhook_handle)

! 02 open and expand bufr file
!-----------------------------
  CALL pbopen(nulbufr,filename,'r',iret)
  IF (iret /= 0) THEN
    WRITE(cl_error,'("** ERROR - BATOR : ExpandBufrFile() can''t open file ",A)') filename
    CALL Abor1(TRIM(cl_error))
  ENDIF
  DO
    CALL pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
    SELECT CASE (iret)
    CASE (-1)
      err = -1
      EXIT
    CASE (:-2)
      WRITE(cl_error,'("** ERROR - BATOR : ExpandBufrFile() can''t read file ",A)') filename
      CALL Abor1(TRIM(cl_error))
    CASE DEFAULT
      iword = kbufl/(jbpw/8)+1
      CALL bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
      IF(iret /= 0) THEN
        WRITE(cl_error,'("ERROR - BATOR : ExpandBufrFile() can''t expand bufr sections 0 to 2 from ",A)') filename
        CALL Abor1(TRIM(cl_error))
      ENDIF
      IF (ksup(6) > 0) THEN
        kel = jwork/ksup(6)
        IF(kel > kelem) kel = kelem
        CALL bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
                  & kel,cnames,cunits,jwork,values,cvals,iret)
        IF (iret == 0) THEN
          CALL busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
          FicNumber = FicNumber + 1
          CALL ControlBufrType(NoConfig,iret)
          IF (iret == 0) THEN
            SELECT CASE (tconfig(NoConfig)%ssensor)
            CASE ('airs')
              CALL airs(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('aqua')
              IF (filename=='BUFR.airsbt') THEN
                CALL airs_amsua(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
              ELSE
                CALL amsua(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
              ENDIF
            CASE ('amsua')
              CALL amsua(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('amsub','saphir','amsr')
              CALL amsub(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('mwri-hsx','mwhsx')
              CALL mwri(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('hirs')
              CALL hirs(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('ascat')
              CALL ascat(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('ersuwi')
              CALL ersuwi(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('geowind')
              CALL geowind(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('sev')
              CALL sev(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('qscat')
              CALL qscat(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('kuscat','oscat')
              CALL kuscat(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('gpsro')
              CALL gpsro(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('ssmi')
              CALL ssmi(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('ssmis')
              CALL ssmis(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('radarv','radar_sp')
              CALL pbclose(nulbufr,iret)
              CALL bator_lbufr_radar(filename,kobs,kw,kfic,TabSlots)
              EXIT
            CASE ('iasi')
              CALL iasi(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('cris')
              CALL cris(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('aeolus')
              CALL aeolus(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_1')
              CALL synop_1(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_2')
              CALL synop_2(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_3')
              CALL synop_3(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_4')
              CALL synop_4(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_5')
              CALL synop_5(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_6')
              CALL synop_6(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_7')
              CALL synop_7(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('buoyomm')
              CALL buoyomm(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('drift')
              CALL DriftBuoy(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('moored')
              CALL Moored(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('acar')
              CALL acar(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
#ifdef OLDBUFR
            CASE ('amdar_old')
                CALL amdar_old(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
#else
            CASE ('amdar','airep')
              IF ( ksec1(6) == 4 .AND. ksec1(7) == 144) THEN
                CALL amdar(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
              ELSE
                CALL airep(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
              ENDIF
<<<<<<< HEAD
#endif
=======
>>>>>>> mf-CY46T1_bf.02
            CASE ('amdaromm')
              IF ( ksec1(6) == 4 .AND. ksec1(7) == NMDEHS) THEN
                CALL modes(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
              ELSE
                CALL amdaromm(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
              ENDIF
            CASE ('gpssol')
              CALL gpssol(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('bathy')
              CALL bathy(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('tesac')
              CALL tesac(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('europro')
              CALL europrofil(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('profil')
              CALL profiler(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('atms')
              CALL atms(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('temp')
              CALL temp(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('PilotPa')
              CALL PilotPa(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('PilotM')
              CALL PilotM(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('tempdrop')
              CALL TempDrop(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('metar')
              CALL Metar(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('gmi')
              CALL Gmi(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
<<<<<<< HEAD
#ifdef OLDBUFR
            CASE ('synop_old')
              CALL synop_old(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('buoy_old')
              CALL buoy_old(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('temp_old')
              CALL temp_old(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('temps_old')
              CALL temps_old(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
=======
#ifdef HIRLAM
            CASE ('temptac')
              CALL temptac(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('tempstac')
              CALL tempstac(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('pilottac')
              CALL pilottac(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('buoytac')
              CALL Buoytac(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
            CASE ('synop_8')
              CALL synop_8(kobs,kw,kel,kfic,tconfig(NoConfig),TabSlots,iterr(:))
>>>>>>> mf-CY46T1_bf.02
#endif
            CASE DEFAULT
              WRITE(batout,'("*** INFO - BATOR : decoding software not implemented for ",A16,".")')tconfig(NoConfig)%ssensor
            END SELECT
          ELSE
            kerrtype = kerrtype + 1
            WRITE(batout,'("* WARNING - BATOR : template inconnu pour fichier N. ",I6)') FicNumber
            print *, ktdlst(1:ktdlen)
          ENDIF
        ELSE
          kerrcount = kerrcount + 1
        ENDIF
      ELSE
        kerrcount = kerrcount + 1
      ENDIF
    END SELECT
  ENDDO

! 03 post-processing
!---------------------------------------------
  SELECT CASE (tconfig(NoConfig)%ssensor)
  CASE ('gpssol')
    CALL Post_Gpssol(kobs,kw,TabSlots,iterr)
  CASE ('amsub')
    CALL Post_Amsub(kpreviousobs,kpreviousw,kobs,kw,iterr)
  CASE ('saphir')
    CALL Post_Saphir(kpreviousobs,kpreviousw,kobs,kw,iterr)
  CASE ('atms')
    CALL Post_Atms(kpreviousobs,kpreviousw,kobs,kw,iterr)
  CASE ('ssmis')
    CALL Post_Ssmis(kpreviousobs,kpreviousw,kobs,kw,iterr)
  END SELECT

! 04 print decoding error and warning messages
!---------------------------------------------
  CALL PrintMessages(tconfig(NoConfig)%ssensor,kobs,(kobs-kpreviousobs),kw,(kw-kpreviousw),iterr(:),kerrcount,kerrtype)
  IF (.NOT.tconfig(NoConfig)%ssensor == 'radarv') CALL pbclose(nulbufr,iret)

! 05 Append space storage for retrieved observations (BAYRAD)
!---------------------------------------------
  inum_sat = -9999
  DO j=0, ksup(6)-1
    IF (values(j*kel+tconfig(NoConfig)%iindice(001007)) /= rabsi) THEN
      inum_sat = NINT(values(j*kel+tconfig(NoConfig)%iindice(001007)))
      EXIT
    ELSE
      CYCLE
    ENDIF
  ENDDO
  
  IF (inum_sat > 0) THEN
    !WRITE(batout, *) 'num_sat ', num_sat
    SELECT CASE (tconfig(NoConfig)%ssensor)
    CASE ('amsub')
      ! for MHS
      IF (ANY(TS_AMSUB(:)%t_select%BAYRAD)) THEN
        CALL POST_BAY(TS_AMSUB(:)%t_select,kpreviousobs,kpreviousw,kobs,kw)
      ENDIF
    CASE ('mwhsx')
      ! for MWHS2
      IF (TS_AMSUB(inum_sat)%t_select%BAYRAD) THEN
        CALL POST_BAY(TS_AMSUB(:)%t_select,kpreviousobs,kpreviousw,kobs,kw)
      ENDIF
    CASE ('saphir')
      ! for SAPHIR
      IF (TS_AMSUB(inum_sat)%t_select%BAYRAD) THEN
        CALL POST_BAY(TS_AMSUB(:)%t_select,kpreviousobs,kpreviousw,kobs,kw)
      ENDIF
    CASE ('atms')
      ! for ATMS
      IF (TS_ATMS(inum_sat)%t_select%BAYRAD) THEN
        CALL POST_BAY(TS_ATMS(:)%t_select,kpreviousobs,kpreviousw,kobs,kw)
      ENDIF
    CASE ('ssmis')
      ! for SSMIS
      IF (ANY(TS_SSMIS(:)%t_select%BAYRAD)) THEN
        CALL POST_BAY(TS_SSMIS(:)%t_select,kpreviousobs,kpreviousw,kobs,kw)
      ENDIF
    CASE ('gmi')
      ! for GMI
      IF (TS_GMI(inum_sat)%t_select%BAYRAD) THEN
        CALL POST_BAY(TS_GMI(:)%t_select,kpreviousobs,kpreviousw,kobs,kw)
      ENDIF
    CASE DEFAULT
      ! bah rien du tout...
    END SELECT
  ENDIF
!---------------------------------------------

  IF (lhook) CALL dr_hook('ExpandBufrFile',1,zhook_handle)

END SUBROUTINE ExpandBufrFile

!**************************************************************************************************
! Subroutine/Function | PrintMessages
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 12/08/2009
!--------------------------------------------------------------------------------------------------
! Description : print warning and information messages from decoding subroutines.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!           08/07/2010 F. Guillaume       : add BUFR file not recognized printing
!**************************************************************************************************
SUBROUTINE PrintMessages(sensor,kobstot,kobscurrent,kwtot,kwcurrent,iterr,kerrcount,kerrtype)

  CHARACTER(LEN=16),                 INTENT(IN) :: sensor
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(IN) :: iterr
  INTEGER(KIND=jpim), INTENT(IN)                :: kobstot, kobscurrent, kerrcount, kerrtype
  INTEGER(KIND=jpib), INTENT(IN)                :: kwtot, kwcurrent
  REAL(KIND=jprd)                               :: zhook_handle

  IF (lhook) CALL dr_hook('PrintMessages',0,zhook_handle)

  IF (kerrcount > 0) WRITE(batout,'(I9," errors detected in BUFR file structure.")') kerrcount
  IF (kerrtype  > 0) WRITE(batout,'(I9," not recognised BUFR file as ",A16,".")') kerrtype,sensor
  WRITE(batout,'(6x,"Selected Obs = ",I9,"  --> ",I12," datas.")') kobscurrent, kwcurrent
  WRITE(batout,'("Total selected Obs = ",I9,"  --> ",I12," datas.")') kobstot,kwtot
  IF (iterr(1) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Sid found :",4X,I9)') iterr(1)
  IF (iterr(2) > 0) WRITE(batout,'(5X,"WARNING - Unknown Sid found :",6X,I9)') iterr(2)
  IF (iterr(3) > 0) WRITE(batout,'(5X,"WARNING - Incorrect date found:",4X,I9)') iterr(3)
  IF (iterr(4) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Scl/Fov found :",I9)') iterr(4)
  IF (iterr(5) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Lat/Lon found :",I9)') iterr(5)
  IF (iterr(6) > 0) WRITE(batout,'(5X,"WARNING - Incorrect sensor found :",X,I9)') iterr(6)
  IF (iterr(7) > 0) WRITE(batout,'(5X,"WARNING - No valid data found :",4X,I9)') iterr(7)
  SELECT CASE (sensor)
  CASE ('iasi')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Pb nb-canal /= 314 :",I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"Bad Quality Flag :",I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Pb mesure aberrante :",I9)') iterr(12)
    IF (iterr(13) > 0) WRITE(batout,'(5X,"Rejets valeurs <150 ou >350 :",I9)') iterr(13)
    IF (iterr(14) > 0) WRITE(batout,'(5X,"err14 :",I9)') iterr(14)
    IF (iterr(15) > 0) WRITE(batout,'(5X,"WARNING - Incorrect zenithal angles : ",I9)') iterr(15)
  CASE ('cris')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Pb nb-canal :",I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"Bad Quality Flag :",I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Pb mesure aberrante :",I9)') iterr(12)
    IF (iterr(13) > 0) WRITE(batout,'(5X,"Rejets valeurs <150 ou >350 :",I9)') iterr(13)
    IF (iterr(14) > 0) WRITE(batout,'(5X,"err14 :",I9)') iterr(14)
  CASE ('gpsro')
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - Levels not read(>nmxlevels)  :",I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Profiles with invalid lat/lon:",I9)') iterr(12)
    IF (iterr(13) > 0) WRITE(batout,'(5X,"WARNING - Levels with invalid lat/lon  :",I9)') iterr(13)
    IF (iterr(14) > 0) WRITE(batout,'(5X,"WARNING - Levels with invalid radcurv  :",I9)') iterr(14)
    IF (iterr(15) > 0) WRITE(batout,'(5X,"WARNING - Levels with invalid imp par  :",I9)') iterr(15)
    IF (iterr(16) > 0) WRITE(batout,'(5X,"WARNING - Levels with invalid ben ang  :",I9)') iterr(16)
    IF (iterr(17) > 0) WRITE(batout,'(5X,"WARNING - Levels with no good data     :",I9)') iterr(17)
    IF (iterr(18) > 0) WRITE(batout,'(5X,"WARNING - Profiles with nblevels_bend<1:",I9)') iterr(18)
    IF (iterr(19) > 0) WRITE(batout,'(5X,"WARNING - Levels with nbfreqs<1        :",I9)') iterr(19)
    IF (iterr(20) > 0) WRITE(batout,'(5X,"WARNING - Profiles with nblevels_refr<1:",I9)') iterr(20)
    IF (iterr(21) > 0) WRITE(batout,'(5X,"WARNING - Profiles with nlev_b /= nlevr:",I9)') iterr(21)
    IF (iterr(22) > 0) WRITE(batout,'(5X,"WARNING - Profiles completely QCed out :",I9)') iterr(22)
    IF (iterr(23) > 0) WRITE(batout,'(5X,"INFO    - Profiles with zstart < 10km  :",I9)') iterr(23)
    IF (iterr(24) > 0) WRITE(batout,'(5X,"INFO    - Level with dN/dZ suspicious  :",I9)') iterr(24)
    IF (iterr(25) > 0) WRITE(batout,'(5X,"INFO    - Level with d2N/dZ2 suspicious:",I9)') iterr(25)
    IF (iterr(26) > 0) WRITE(batout,'(5X,"WARNING - Profiles with nblevels_temp<1:",I9)') iterr(26)
    IF (iterr(27) > 0) WRITE(batout,'(5X,"WARNING - Profiles with nlev_b /= nlevt:",I9)') iterr(27)
    IF (iterr(28) > 0) WRITE(batout,'(5X,"INFO    - Level with missing ref or hgt:",I9)') iterr(28)
    IF (iterr(29) > 0) WRITE(batout,'(5X,"INFO    - Level with missing temperatur:",I9)') iterr(29)
    IF (iterr(30) > 0) WRITE(batout,'(5X,"INFO    - Level with missing geopot hgt:",I9)') iterr(30)
    IF (iterr(31) > 0) WRITE(batout,'(5X,"INFO    - Profiles with confiden<=99.9%:",I9)') iterr(31)
    IF (iterr(32) > 0) WRITE(batout,'(5X,"INFO    - Profiles marked as bad produc:",I9)') iterr(32)
    IF (iterr(33) > 0) WRITE(batout,'(5X,"INFO    - Profiles with bad excess proc:",I9)') iterr(33)
    IF (iterr(34) > 0) WRITE(batout,'(5X,"INFO    - Profiles with bad bend a proc:",I9)') iterr(34)
    IF (iterr(35) > 0) WRITE(batout,'(5X,"INFO    - Profiles are bkground product:",I9)') iterr(35)
    IF (iterr(36) > 0) WRITE(batout,'(5X,"INFO    - Levels failed QC2 b/c miss N :",I9)') iterr(36)
    IF (iterr(37) > 0) WRITE(batout,'(5X,"INFO    - Levels failed QC3 b/c miss N :",I9)') iterr(37)
  CASE ('sev')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Incorrect zenithal angles : ",I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Tb : ",I9)') iterr(11)
  CASE ('airs')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Incorrect nb channels : ",I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Tb : ",I9)') iterr(11)
  CASE ('ascat')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - ASCAT cells xygrid <> ASCAT_XYGRID : ",I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - ????????? : ",I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Cell index out range :",I9)') iterr(12)
  CASE ('geowind')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Incorrect pression  : ",I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - Incorrect wind  : ",I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Unwanted productor : ",I9)') iterr(12)
    IF (iterr(13) > 0) WRITE(batout,'(5X,"WARNING - rejet type bufr pour qi non prevu : ",I9)') iterr(13)
  CASE ('ssmi')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Rejected surface type : ",I9)') iterr(10)
  CASE ('aeolus')
    IF (iterr(10) > 0) WRITE(BATOUT,'(a32,i8)') 'WARNING - Pb de base sur BUFR : ',iterr(10)
#ifdef OLDBUFR
  CASE ('synop_1','synop_2','synop_3','synop_4','synop_5','synop_6','synop_7','synop_old')
#else
  CASE ('synop_1','synop_2','synop_3','synop_4','synop_5','synop_6','synop_7')
#endif
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Pmer nulle : ",8X,I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - durees RR douteuses : ",2X,I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Pb identifiant OMM : ",4X,I9)') iterr(12)
    IF (iterr(13) > 0) WRITE(batout,'(5X,"WARNING - Pression nulle : ",4X,I9)') iterr(13)
    IF (iterr(14) > 0) WRITE(batout,'(5X,"WARNING - rejet radomeh  : ",4X,I9)') iterr(14)
    IF (iterr(15) > 0) WRITE(batout,'(5X,"WARNING - rejet origine  : ",4X,I9)') iterr(15)
  CASE ('modes','acar','airep','amdar','amdaromm')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - vertical coordinate missing : ",X,I9)') iterr(10)
  CASE ('gpssol')
    IF (iterr(15) >= 0) WRITE(batout,'(5X,"INFO    - active observations : ",10X,I9)') iterr(15)
    IF (iterr(16) >= 0) WRITE(batout,'(5X,"INFO    - passive observations deleted : ",1X,I9)') iterr(16)
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - altitude missing : ",11X,I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - Time significance <> 23 : ",4X,I9)') iterr(11)
    IF (iterr(12) > 0) WRITE(batout,'(5X,"WARNING - Incorrect Time period : ",6X,I9)') iterr(12)
    IF (iterr(13) > 0) WRITE(batout,'(5X,"WARNING - identifiant incorrect : ",6X,I9)') iterr(13)
    IF (iterr(14) > 0) WRITE(batout,'(5X,"WARNING - elevation incorrecte : ",7X,I9)') iterr(14)
  CASE ('atms')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - Incorrect nb channels : ",I9)') iterr(10)
  CASE ('temp')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - No levels : ",17X,I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - level out : ",17X,I9)') iterr(11)
#ifdef HIRLAM
  CASE ('temptac','tempstac','pilottac')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - No levels : ",17X,I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - level out : ",17X,I9)') iterr(11)
#endif
  CASE ('metar')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - altitude missing : ",11X,I9)') iterr(10)
  CASE ('gmi')
    IF (iterr(10) > 0) WRITE(batout,'(5X,"WARNING - altitude missing : ",11X,I9)') iterr(10)
    IF (iterr(11) > 0) WRITE(batout,'(5X,"WARNING - Incorrect zenithal angles : ",I9)') iterr(11)
  CASE DEFAULT
  END SELECT

  IF (lhook) CALL dr_hook('PrintMessages',1,zhook_handle)

END SUBROUTINE PrintMessages

!**************************************************************************************************
! Subroutine/Function | ControlBufrType
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 09/09/2009
!--------------------------------------------------------------------------------------------------
! Description : check whether the BUFR file contains the desired data.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!           08/07/2010 F. Guillaume       : check the whole unexpanded descriptors array
!           20/02/2014 F. Guillaume       : add the possibility to check a partial unexpanded
!                                           descriptors array(n) (from 1 to (n - ignored))
!           17/11/2017 F.Guillaume        : extend partial unexpanded descriptors array checking
!                                           when useless ones are at the begining.
!**************************************************************************************************
SUBROUTINE ControlBufrType(NoConfig,iret)

  INTEGER(KIND=jpim),INTENT(OUT)   :: iret
  INTEGER(KIND=jpim),INTENT(INOUT) :: NoConfig
  INTEGER(KIND=jpim)               :: i, imin, ignored, FirstValid
<<<<<<< HEAD
  REAL(KIND=jprb)                  :: zhook_handle
=======
  REAL(KIND=jprd)                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('ControlBufrType',0,zhook_handle)

  iret = 1
  ignored = COUNT(tconfig(NoConfig)%ictrlcodage(:) .LT. 0)
  FirstValid = 1
  do while (tconfig(NoConfig)%ictrlcodage(FirstValid) < 0 .and. FirstValid < SIZE(tconfig(NoConfig)%ictrlcodage))
    FirstValid = FirstValid + 1
  enddo
  imin = MIN(ktdlen, SIZE(tconfig(NoConfig)%ictrlcodage) - ignored)
  SELECT CASE (SIZE(tconfig(NoConfig)%ictrlcodage) == ktdlen .AND. &
             & ALL(tconfig(NoConfig)%ictrlcodage(FirstValid:FirstValid+imin-1) .EQ. ktdlst(FirstValid:FirstValid+imin-1)))
  CASE (.TRUE.)
    iret = 0
    IF (tconfig(NoConfig)%LPrint) THEN
      WRITE(batout,'("*** INFO - BATOR : Selected template ",I3," -> ",A16)') NoConfig,tconfig(NoConfig)%ssensor
      SELECT CASE (tconfig(NoConfig)%ssensor)
      CASE ('synop_1','synop_2','synop_3','synop_4','synop_5','synop_6','synop_7','synop_old')
        IF (tconfig(NoConfig)%iindice(010051) == -1) THEN
          WRITE(batout,'(">>>>>  INFO : On request, not using PMSL")')
        ENDIF
        IF (tconfig(NoConfig)%iindice(010004) == -1) THEN
          WRITE(batout,'(">>>>>  INFO : On request, not using Ps")')
        ENDIF
      END SELECT
      tconfig(NoConfig)%LPrint = .FALSE.
    ENDIF
  CASE DEFAULT
    DO i=1,INbTypeBufr
      ignored = COUNT(tconfig(i)%ictrlcodage(:) .LT. 0)
      FirstValid = 1
      do while (tconfig(i)%ictrlcodage(FirstValid) < 0 .and. FirstValid < SIZE(tconfig(i)%ictrlcodage))
        FirstValid = FirstValid + 1
      enddo
      imin = MIN(ktdlen, SIZE(tconfig(i)%ictrlcodage) - ignored)
      if (SIZE(tconfig(i)%ictrlcodage) == ktdlen .AND. &
        & ALL(tconfig(i)%ictrlcodage(FirstValid:FirstValid+imin-1) .EQ. ktdlst(FirstValid:FirstValid+imin-1))) then
        NoConfig = i
        iret     = 0
        IF (tconfig(NoConfig)%LPrint) THEN
          WRITE(batout,'("*** INFO - BATOR : Selected template ",I3," -> ",A16)') NoConfig,tconfig(NoConfig)%ssensor
          SELECT CASE (tconfig(NoConfig)%ssensor)
          CASE ('synop_1','synop_2','synop_3','synop_4','synop_5','synop_6','synop_7','synop_old')
            IF (tconfig(NoConfig)%iindice(010051) == -1) THEN
              WRITE(batout,'(">>>>>  INFO : On request, not using PMSL")')
            ENDIF
            IF (tconfig(NoConfig)%iindice(010004) == -1) THEN
              WRITE(batout,'(">>>>>  INFO : On request, not using Ps")')
            ENDIF
          END SELECT
          tconfig(NoConfig)%LPrint = .FALSE.
        ENDIF
        EXIT
      ENDIF
    ENDDO
  END SELECT

  IF (lhook) CALL Dr_Hook('ControlBufrType',1,zhook_handle)

END SUBROUTINE ControlBufrType

!**************************************************************************************************
! Subroutine/Function | Print_Satsel
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 08/07/2009
!--------------------------------------------------------------------------------------------------
! Description : impression des parametres de selection des observations de la structure satobsel.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!**************************************************************************************************
SUBROUTINE Print_Satsel(struct,sid)

  TYPE(satobssel),INTENT(INOUT) :: struct
  INTEGER(KIND=jpim),INTENT(IN) :: sid
  integer(kind=jpim)            :: i
  REAL(KIND=jprd)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('Print_Satsel',0,zhook_handle)

  IF (struct%LPrint) THEN
    WRITE(batout,'("*** Selection des observations pour SID ",I4)') sid
    WRITE(batout,'("  - Scanline de depart             : ",I4)') struct%SclStart
    WRITE(batout,'("  - Entrelacement des Scanlines    : ",L8)') struct%FovInterlace
    WRITE(batout,'("  - Saut de Scanline               : ",I4)') struct%SclJump

    SELECT CASE (struct%TabFov(1))
    CASE (-9)
      WRITE(batout,*) "    - WARNING : Aucun Fov n'est selectionne."
    CASE (-1)
      WRITE(batout,*) "    - Tous les Fov sont selectionnes."
    CASE DEFAULT
      i = 1
      WRITE(batout,*) " - liste des Fov : "
      DO WHILE (struct%TabFov(i) >= 0)
        i = i + 1
      ENDDO
      WRITE(batout,*) struct%TabFov(1:i-1)
    END SELECT

    IF (struct%FovInterlace) THEN
      SELECT CASE (struct%TabFovInterlace(1))
      CASE (-9)
        WRITE(batout,*) "    - WARNING : Aucun Fov en entrelacement n'est selectionne."
      CASE (-1)
        WRITE(batout,*) "    - Tous les Fov en entrelacement sont selectionnes."
      CASE DEFAULT
        i = 1
        WRITE(batout,*) " - liste des Fov en entrelacement : "
        DO WHILE (struct%TabFovInterlace(i) >= 0)
          i = i + 1
        ENDDO
        WRITE(batout,*) struct%TabFovInterlace(1:i-1)
      END SELECT
    ELSE
    ENDIF

    WRITE(batout,*) " - nbre de canaux attendus : ",struct%NbChannels
    SELECT CASE (struct%ChannelsList(1))
    CASE(-9)
      WRITE(batout,*) "    - WARNING : Aucun canal n'est selectionne."
    CASE(-1)
      WRITE(batout,*) "    - Tous les canaux sont selectionnes."
    CASE DEFAULT
      i = 1
      WRITE(batout,*) " - liste des canaux : "
      DO WHILE (struct%ChannelsList(i) >= 0)
        i = i + 1
      ENDDO
      WRITE(batout,*) struct%ChannelsList(1:i-1)
    END SELECT
    struct%LPrint = .FALSE.
  ENDIF

  IF (lhook) CALL Dr_Hook('Print_Satsel',1,zhook_handle)

END SUBROUTINE Print_Satsel

!**************************************************************************************************
! Subroutine/Function | Print_Satsid
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 08/07/2009
!--------------------------------------------------------------------------------------------------
! Description : impression du SID de substitution (fic.BUFR -> ODB) d'un satellite s'il existe.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!**************************************************************************************************
SUBROUTINE Print_Satsid(struct,sid)

  TYPE(satobssid),INTENT(INOUT) :: struct
  INTEGER(KIND=jpim),INTENT(IN) :: sid
  REAL(KIND=jprd)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('Print_Satsid',0,zhook_handle)

!  IF (struct%LPrint) WRITE(batout,*) "*** INFO - BATOR : SID ",sid," in BUFR becomes SID ", &
!                                   & struct%ModSid," in ODB."
  IF (struct%LPrint) WRITE(batout,'("*** INFO - BATOR : SID ",I3," in BUFR becomes SID ",I3," in ODB.")') sid, struct%ModSid

  struct%LPrint = .FALSE.

  IF (lhook) CALL Dr_Hook('Print_Satsid',1,zhook_handle)

END SUBROUTINE Print_Satsid


!**************************************************************************************************
! Subroutine/Function | Print_Satsens
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 08/07/2009
!--------------------------------------------------------------------------------------------------
! Description : impression du numero de sensor de substitution (fic.BUFR -> ODB) d'un satellite
!               s'il existe.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!**************************************************************************************************
SUBROUTINE Print_Satsens(struct,sid,sensor)

  TYPE(satobssens),INTENT(INOUT):: struct
  INTEGER(KIND=jpim),INTENT(IN) :: sid
  INTEGER(KIND=jpim),INTENT(IN) :: sensor
  REAL(KIND=jprd)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('Print_Satsens',0,zhook_handle)

!  IF (struct%LPrint) WRITE(batout,*) "*** INFO - BATOR : sensor ",sensor," for SID ",sid," becomes ", &
!                                   & struct%ModSensor
  IF (struct%LPrint) WRITE(batout,'("*** INFO - BATOR : sensor ",I3," for SID ",I3," becomes ",I3)') sensor, sid, struct%ModSensor

  struct%LPrint = .FALSE.

  IF (lhook) CALL Dr_Hook('Print_Satsens',1,zhook_handle)

END SUBROUTINE Print_Satsens

!**************************************************************************************************
! Subroutine/Function | Print_Satsurf
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 08/07/2009
!--------------------------------------------------------------------------------------------------
! Description : impression du tableau des types de surface avec indication de rejet.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!**************************************************************************************************
SUBROUTINE Print_Satsurf(struct,sid)

  TYPE(satobssurf),INTENT(INOUT):: struct
  INTEGER(KIND=jpim),INTENT(IN) :: sid
  INTEGER(KIND=jpim)            :: i
  REAL(KIND=jprd)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('Print_Satsurf',0,zhook_handle)

  IF (struct%LPrint) THEN
    WRITE(batout,*) ">>>>> INFO : surface codes selected for SID ",sid," : ",struct%SurfList
    WRITE(batout,'(A)',ADVANCE='no') "                                                      "
    DO i = 0, (nmxsur - 2)
      WRITE(batout,'(I3)',ADVANCE='no') i
    ENDDO
    WRITE(batout,'(I3)',ADVANCE='yes') i
    struct%LPrint = .FALSE.
  ENDIF

  IF (lhook) CALL Dr_Hook('Print_Satsurf',1,zhook_handle)

END SUBROUTINE Print_Satsurf

!**************************************************************************************************
! Subroutine/Function | SelSclAndFov
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 08/07/2009
!--------------------------------------------------------------------------------------------------
! Description : selection des donnees (satellites) par Scanline et Field of view.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!           09/07/2012 F. Guillaume       : interlacement bugfix (L.F. Meunier)
!**************************************************************************************************
FUNCTION SelSclAndFov(Scanline,FieldOfView,Struct)

  LOGICAL                       :: SelSclAndFov
  INTEGER(KIND=jpim),INTENT(IN) :: Scanline,FieldOfView
  TYPE(satobssel),INTENT(IN)    :: Struct
  INTEGER(KIND=jpim)            :: Current
  REAL(KIND=jprd)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('SelSclAndFov',0,zhook_handle)

  IF (Struct%TabFov(1) == -1) THEN
    Current = -1
  ELSE
    Current = FieldOfView
  ENDIF

  SELECT CASE (MOD(Struct%SclStart+Scanline, Struct%SclJump+1))
    CASE (0)
      SELECT CASE (Struct%FovInterlace .and. MOD(Scanline+Struct%SclStart,(Struct%SclJump+1)*2) == 0)
        CASE (.TRUE.)
          SelSclAndFov = any(Struct%TabFovInterlace(:) .EQ. Current)
        CASE (.FALSE.)
          SelSclAndFov = any(Struct%TabFov(:) .EQ. Current)
      END SELECT
    CASE DEFAULT
      SelSclAndFov = .FALSE.
  END SELECT

  IF (lhook) CALL Dr_Hook('SelSclAndFov',1,zhook_handle)

END FUNCTION SelSclAndFov

!**************************************************************************************************
! Subroutine/Function | SelChannels
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 08/07/2009
!--------------------------------------------------------------------------------------------------
! Description : selection des donnees (satellites) par canaux.
!--------------------------------------------------------------------------------------------------
! History :
!           16/06/2010 F. Guillaume       : Dr_Hook call added.
!           04/05/2015 LF. Meunier        : Use Struct%NbChannels to optimise things
!           04/05/2015 LF. Meunier        : Use the precompiler with Intel (to force inlining)
!**************************************************************************************************

#ifdef XX__INTEL_COMPILER

#define SelChannels(Channel,Struct) ((Struct%ChannelsList(1) == -1) .OR. \
    (ANY(Struct%ChannelsList(1:Struct%NbChannels) .EQ. Channel)))

#else

FUNCTION SelChannels(Channel,Struct)

  LOGICAL                       :: SelChannels
  INTEGER(KIND=jpim),INTENT(IN) :: Channel
  TYPE(satobssel),INTENT(IN)    :: Struct
  REAL(KIND=jprd)               :: zhook_handle

  IF (lhook) CALL Dr_Hook('SelChannels',0,zhook_handle)

  IF (Struct%ChannelsList(1) == -1 ) THEN
    SelChannels = .TRUE.
  ELSE
    SelChannels = ANY(Struct%ChannelsList(1:Struct%NbChannels) .EQ. Channel)
  ENDIF

  IF (lhook) CALL Dr_Hook('SelChannels',1,zhook_handle)

END FUNCTION SelChannels

#endif

!**************************************************************************************************
! Subroutine/Function | Ew
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 31/03/2011
!--------------------------------------------------------------------------------------------------
! Description : calcul de l'humidite a 2m a partir de T et Td
!--------------------------------------------------------------------------------------------------
! History :
!
!**************************************************************************************************
FUNCTION Ew(Tempe)

  REAL(KIND=jprd)               :: Ew
  REAL(KIND=jprd),INTENT(IN)    :: Tempe
<<<<<<< HEAD
  REAL(KIND=jprb)               :: zhook_handle
=======
  REAL(KIND=jprd)               :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('Ew',0,zhook_handle)

  Ew = EXP(60.22274788372_jprd - 27.60156807553_jprd * MAX(0._jprd,SIGN(1._jprd,273.16_jprd - Tempe)) -&
        & (6822.400210096_jprd - 526.9788711908_jprd * MAX(0._jprd,SIGN(1._jprd,273.16_jprd - Tempe)))/Tempe -&
        & LOG(Tempe) * (5.139266694451_jprd - 4.576133536908_jprd * MAX(0._jprd,SIGN(1._jprd,273.16_jprd - Tempe))))

  IF (lhook) CALL Dr_Hook('Ew',1,zhook_handle)

END FUNCTION Ew

!**************************************************************************************************
! Subroutine/Function | Foew
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 10/10/2017
!--------------------------------------------------------------------------------------------------
! Description : FONCTION DE LA TENSION DE VAPEUR SATURANTE (from fcttrm.func.h).
!--------------------------------------------------------------------------------------------------
! History :
!
!**************************************************************************************************
FUNCTION Foew(PTARG,PDELARG)
  REAL(KIND=JPRD)            :: Foew
  REAL(KIND=JPRD),intent(in) :: PTARG
  REAL(KIND=JPRD),intent(in) :: PDELARG
  REAL(KIND=jprd)            :: zhook_handle

  IF (lhook) CALL Dr_Hook('Foew',0,zhook_handle)

  Foew = EXP((RALPW+PDELARG*RALPD) - (RBETW+PDELARG*RBETD) / PTARG - (RGAMW+PDELARG*RGAMD) * LOG(PTARG))

  IF (lhook) CALL Dr_Hook('Foew',1,zhook_handle)
END FUNCTION Foew

!**************************************************************************************************
! Subroutine/Function | Foqs
! Source Filename     | bator_decodbufr_mod.F90
! author              | F. Guillaume (CNRM/GMAP/OBS)
! creation date       | 10/10/2017
!--------------------------------------------------------------------------------------------------
! Description : FONCTION HUMIDITE SPECIFIQUE SATURANTE (from fcttrm.func.h).
!--------------------------------------------------------------------------------------------------
! History :
!
!**************************************************************************************************
FUNCTION Foqs(PESPFAR)
  REAL(KIND=JPRD)            :: Foqs
  REAL(KIND=JPRD),intent(in) :: PESPFAR
  REAL(KIND=jprd)            :: zhook_handle

  IF (lhook) CALL Dr_Hook('Foqs',0,zhook_handle)

  Foqs = PESPFAR / (1.0_JPRD+RETV*MAX(0.0_JPRD,(1.0_JPRD-PESPFAR)))

  IF (lhook) CALL Dr_Hook('Foqs',1,zhook_handle)
END FUNCTION Foqs

!**************************************************************************************************
! Subroutine/Function | Airs_Amsua
! Source Filename     | bator_decodbufr_mod.F90
! Author              | D. PUECH (CNRM/GMAP/OBS)
! Creation Date       | 01/06/2004
!--------------------------------------------------------------------------------------------------
! Description : ancienne routine de decodage des AMSUA Aqua (couplage avec les AIRS)
!--------------------------------------------------------------------------------------------------
! History :
!           14/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
!           04/09/2013 LF. Meunier (CNRM/GMAP/OBS) : Ajout d'un controle sur l'altitude station
!**************************************************************************************************
SUBROUTINE Airs_Amsua(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: j, jc, isaut, iobs0
  INTEGER(KIND=jpim)                               :: inbsaut, nbchannels
  INTEGER(KIND=jpib)                               :: kw0
  INTEGER(KIND=jpim)                               :: inbkw,ifov,iscl
  REAL(KIND=jprd)                                  :: vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('AIRS_AMSUA',0,zhook_handle)

  inbsaut    = 1
  isaut      = 0
  nbchannels = 15
  iobs0      = kobs

! - boucle sur les subsets
    DO j=0, ksup(6)-1

! --- recuperation et test du Field Of View et Scanline Number
      IF (values(j*kel+1379) /= rabsi .AND. values(j*kel+3) /= rabsi) THEN
        ifov = NINT(values(j*kel+1379))
        iscl = NINT(values(j*kel+3))
      ELSE
        iterr(4) = iterr(4) + 1
        isaut    = isaut + 1
        CYCLE
      ENDIF

! --- controle lat/lon
      vlat = values(j*kel+1375)
      vlon = values(j*kel+1376)
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        isaut    = isaut + 1
        CYCLE
      ENDIF

! --- controle date
      IF (.NOT.(VerifDate(INT(values(j*kel+1369:j*kel+1374)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        isaut    = isaut + 1
        CYCLE
      ENDIF

      kobs = kobs + 1

! --- recuperation de l'observation
      zent(kobs,nciotp) = NSATEM
      zent(kobs,ncirfl) = 11111
      zent(kobs,ncioch) = 160*1000+NGTHRB
      clsid(kobs)       = '     222'
      zent(kobs,ncialt) = values(j*kel+5)
      zent(kobs,ncidat) = values(j*kel+1369)*10000+values(j*kel+1370)*100+values(j*kel+1371)
      zent(kobs,ncietm) = values(j*kel+1372)*10000+values(j*kel+1373)*100+values(j*kel+1374)
      zent(kobs,ncilat) = vlat
      zent(kobs,ncilon) = vlon
      zent(kobs,ncinlv) = nbchannels
      zent(kobs,ncirln) = ktdlst(1)

      zentsup(kobs,1)   = 3
      zentsup(kobs,2)   = iscl
      zentsup(kobs,3)   = ifov
      zentsup(kobs,5)   = values(j*kel+5)     ! hauteur station
      zentsup(kobs,6)   = values(j*kel+1377)  ! sat. zenith angle
      zentsup(kobs,7)   = values(j*kel+1378)  ! azimuth
      zentsup(kobs,9)   = values(j*kel+6)     ! solar zenith angle
      zentsup(kobs,10)  = values(j*kel+7)     ! solar azimuth

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,ncialt) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      kw0   = kw
      inbkw = 0

      DO jc=1, nbchannels
        IF (values(j*kel+1379+(jc*4)) /= rabsi) THEN
          inbkw               = inbkw + 1
          zwagon(kw0+inbkw,1) = Varno%rawbt
          zwagon(kw0+inbkw,2) = values(j*kel+1376+(jc*4))-27  ! numero de canal
          zwagon(kw0+inbkw,3) = values(j*kel+1377+(jc*4))     ! log-10 of temperature radiance central wavenumber
          zwagon(kw0+inbkw,4) = values(j*kel+1379+(jc*4))     ! temperatures de brillance
          zwagon(kw0+inbkw,5) = 32783
        ENDIF
      ENDDO

! --- selection des donn�es : 1 / inbsaut
      IF (isaut < inbsaut-1) THEN
        isaut = isaut + 1
        kobs  = kobs - 1
        kw    = kw0
        CYCLE
      ELSE
        IF (inbkw == 0) THEN
          kobs = kobs - 1
          kw   = kw0
        ELSE
          kw                = kw + inbkw
          zent(kobs,ncinlv) = inbkw
        ENDIF
        isaut = 0
      ENDIF
    ENDDO

  IF (lhook) CALL Dr_Hook('AIRS_AMSUA',1,zhook_handle)

END SUBROUTINE airs_amsua

!**************************************************************************************************
! Subroutine/Function | Hirs
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 01/04/2007
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           14/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
!           06/12/2010 F. GUILLAUME : rajout de iprodsec (sous-centre producteur)
!           04/09/2013 LF. Meunier (CNRM/GMAP/OBS) : Ajout d'un controle sur l'altitude station
!**************************************************************************************************
SUBROUTINE Hirs(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpim)                :: ifov,iscl,num_sat,inddate,iprodsec
  INTEGER(KIND=jpib)                :: kw0
  REAL(KIND=jprd)                   :: vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('HIRS',0,zhook_handle)

  iobs0    = kobs

! - boucle sur les subsets
    DO j=0, ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(ts_hirs(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- recuperation et test du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005043)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- selection des observation en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,ts_hirs(num_sat)%t_select))) THEN
        CYCLE
      ENDIF

! --- recuperation et test des Latitude et Longitude
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! --- recuperation et controle du sous-centre d'origine
      iprodsec = ksec1(16)
      IF (iprodsec == 0 .AND. values(j*kel+tconfig%iindice(001034)) /= RABSI ) THEN
        iprodsec = NINT(values(j*kel+tconfig%iindice(001034)))
      ENDIF

      kobs = kobs + 1

! --- recuperation de l'observation
      zent(kobs,nciotp) = NSATEM
      zent(kobs,ncirfl) = 11111
      zent(kobs,ncioch) = iprodsec*1000000+ksec1(3)*1000+NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat
      zent(kobs,ncialt) = values(j*kel+tconfig%iindice(007001))
      zent(kobs,ncidat) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,ncietm) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,ncilat) = vlat
      zent(kobs,ncilon) = vlon
      zent(kobs,ncirln) = ktdlst(1)

      zentsup(kobs,1)   = values(j*kel+tconfig%iindice(002048))    ! type de capteur
      zentsup(kobs,2)   = iscl
      zentsup(kobs,3)   = ifov
      zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007001))   ! hauteur station
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007024))   ! sat. zenith angle
      zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005021))   ! azimuth
      zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007025))   ! solar zenith angle
      zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005022))   ! solar azimuth

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,ncialt) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      kw0 = 0

      DO jc=0, tconfig%icheck(1)- 1
        IF (values(j*kel+tconfig%iindice(012063)+(jc*6)) /= rabsi .AND. &
           & SelChannels(NINT(values(j*kel+tconfig%iindice(002150)+(jc*6))),ts_hirs(num_sat)%t_select)) THEN
          kw0                = kw0 + 1
          zwagon((kw0+kw),1) = Varno%rawbt
          zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(002150)+(jc*6))       ! numero de canal
          zwagon((kw0+kw),4) = values(j*kel+tconfig%iindice(012063)+(jc*6))       ! temperatures de brillance
          zwagon((kw0+kw),5) = 32783
        ENDIF
      ENDDO

! --- il faut au moins un niveau correct pour valider l'observation
      IF (kw0 == 0) THEN
        kobs = kobs - 1
        iterr(7) = iterr(7) + 1
      ELSE
        kw = kw + kw0
        zent(kobs,ncinlv)=kw0
      ENDIF
    ENDDO

  IF (lhook) CALL Dr_Hook('HIRS',1,zhook_handle)

END SUBROUTINE hirs

!**************************************************************************************************
! Subroutine/Function | Amsub
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 01/04/2006
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           14/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
!           06/12/2010 F. GUILLAUME : rajout de iprodsec (sous-centre producteur)
!           12/10/2012 L.F. MEUNIER : add Tb checking
!           04/09/2013 LF. Meunier (CNRM/GMAP/OBS) : Ajout d'un controle sur l'altitude station
!           16/09/2013 P.Chambon & F. Guillaume : adaptation for megha-tropiques satellite
!           20/07/2017 F. SUZAT & F. Guillaume  : adaptation pour amsr2
!**************************************************************************************************
SUBROUTINE Amsub(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpim)                :: ifov,iscl, jump, map_channel, pos_TbHr, pos_ChanHr
  INTEGER(KIND=jpim)                :: num_sat, sensor, inddate, iprodsec
  INTEGER(KIND=jpib)                :: kw0
  REAL(KIND=jprd)                   :: vlat, vlon, Tb
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('AMSUB',0,zhook_handle)

  iobs0    = kobs

! - boucle sur les subsets
    DO j=0, ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(ts_amsub(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- recuperation et test du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005043)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- selection des observation en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,ts_amsub(num_sat)%t_select))) THEN
        CYCLE
      ENDIF

! --- recuperation et test des Latitude et Longitude
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(verifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! --- recuperation du sensor et traitement
      IF (values(j*kel+tconfig%iindice(002048)) /= rabsi) THEN
        sensor = NINT(values(j*kel+tconfig%iindice(002048)))
        SELECT CASE (ts_amsub(num_sat)%t_satsens%ModSensor)
        CASE (-1)
        CASE (-9)
          iterr(6) = iterr(6) + 1
          CYCLE
        CASE DEFAULT
          CALL PrintSelect(ts_amsub(num_sat)%t_satsens,num_sat,sensor)
          sensor = ts_amsub(num_sat)%t_satsens%ModSensor
        END SELECT
      ELSE
        iterr(6) = iterr(6) + 1
        CYCLE
      ENDIF

! --- recuperation et controle du sous-centre d'origine
      iprodsec = ksec1(16)
      IF (iprodsec == 0 .AND. tconfig%iindice(001034) /= -1) THEN
          IF (values(j*kel+tconfig%iindice(001034)) /= RABSI ) THEN
            iprodsec = NINT(values(j*kel+tconfig%iindice(001034)))
          ENDIF
      ENDIF

      kobs = kobs + 1

! --- recuperation de l'observation
      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = iprodsec*1000000+ksec1(3)*1000+NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat
      zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007001))
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIRLN) = ktdlst(1)

      zentsup(kobs,1)   = sensor
      zentsup(kobs,2)   = iscl
      zentsup(kobs,3)   = ifov
      zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007001))   ! hauteur station
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007024))   ! sat. zenith angle
      zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005021))   ! azimuth
      zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007025))   ! solar zenith angle
      zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005022))   ! solar azimuth

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,NCIALT) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      kw0     = 0

      SELECT CASE(num_sat)
      CASE(440)
        map_channel = 53
        jump        =  9
      CASE(122)          !FGFG for SID=122 we also get HR channels 13 & 14 with FOV = 2
        map_channel =  0
        jump        =  5
        pos_TbHr    = j*kel+tconfig%iindice(012063) + (tconfig%icheck(1)-1) * jump + tconfig%ioffset(1)
        pos_ChanHr  = j*kel+tconfig%iindice(002150) + (tconfig%icheck(1)-1) * jump + tconfig%ioffset(1)
      CASE DEFAULT
        map_channel = 42
        jump        =  6
      END SELECT

      DO jc=0, tconfig%icheck(1) - 1
        Tb = values(j*kel+tconfig%iindice(012063)+(jc*jump))
        IF (SelChannels(NINT(values(j*kel+tconfig%iindice(002150)+(jc*jump)))-map_channel,TS_AMSUB(num_sat)%t_select)) THEN
          IF (Tb > 50. .AND. Tb < 350.) THEN
            kw0                = kw0 + 1
            zwagon((kw0+kw),1) = Varno%rawbt
            zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(002150)+(jc*jump))-map_channel    ! numero de canal
            zwagon((kw0+kw),4) = Tb                                                             ! temperatures de brillance
            zwagon((kw0+kw),5) = 32783
            IF (num_sat == 122) THEN
              IF (MOD(NINT(zwagon(kw0+kw,2)),2) == 1) THEN 
                zwagon((kw0+kw),2) = zwagon((kw0+kw),2) + 1
              ELSE
                zwagon((kw0+kw),2) = zwagon((kw0+kw),2) - 1
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDDO

      IF (num_sat == 122) THEN
        jump = 9
        DO jc=0, tconfig%icheck(2) - 1
          Tb = values(pos_TbHr+(jc*jump))
          IF (SelChannels(NINT(values(pos_ChanHr+(jc*jump)))-map_channel,TS_AMSUB(num_sat)%t_select)) THEN
            IF (Tb > 50. .AND. Tb < 350.) THEN
              kw0                = kw0 + 1
              zwagon((kw0+kw),1) = 119
              zwagon((kw0+kw),2) = values(pos_ChanHr+(jc*jump))-map_channel    ! numero de canal
              zwagon((kw0+kw),4) = Tb                                          ! temperatures de brillance
              zwagon((kw0+kw),5) = 32783
              IF (MOD(NINT(zwagon(kw0+kw,2)),2) == 1) THEN 
                zwagon((kw0+kw),2) = zwagon((kw0+kw),2) + 1
              ELSE
                zwagon((kw0+kw),2) = zwagon((kw0+kw),2) - 1
              ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDIF

! --- il faut au moins un niveau correct pour valider l'observation
      IF (kw0 == 0) THEN
        kobs = kobs - 1
        iterr(7) = iterr(7) + 1
      ELSE
        kw = kw + kw0
        zent(kobs,NCINLV) = kw0
      ENDIF
    ENDDO

IF (lhook) CALL Dr_Hook('AMSUB',1,zhook_handle)

END SUBROUTINE amsub

!**************************************************************************************************
! Subroutine/Function | Mwri
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2018
!--------------------------------------------------------------------------------------------------
! Description : decoding software for MWRI(from eumetsat) and MWHS data
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Mwri(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)   :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)   :: kw
  INTEGER(kind=jpim), INTENT(IN)      :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)    :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                  :: j, jc, iobs0
  INTEGER(KIND=jpim)                  :: ifov, iscl
  INTEGER(KIND=jpim)                  :: num_sat, sensor, inddate, iprodsec
  INTEGER(KIND=jpib)                  :: kw0
<<<<<<< HEAD
  REAL(KIND=jprd)                     :: vlat, vlon, Tb
=======
  REAL(KIND=jprb)                     :: vlat, vlon, Tb
>>>>>>> mf-CY46T1_bf.02
  TYPE(S_AMSUB),DIMENSION(:),POINTER  :: struct
  REAL(KIND=jprb)                     :: zhook_handle
  

  IF (lhook) CALL Dr_Hook('MWRI',0,zhook_handle)

  iobs0    = kobs

! - boucle sur les subsets
    DO j=0, ksup(6)-1

! --- recuperation de la structure en fonction du sensor
      IF (values(j*kel+tconfig%iindice(002019)) /= rabsi) THEN
        sensor = NINT(values(j*kel+tconfig%iindice(002019)))
        SELECT CASE (sensor)
        CASE(953)
          struct => ts_amsub
        CASE(938)
          struct => ts_mwri
        CASE DEFAULT
          iterr(6) = iterr(6) + 1
          CYCLE
        END SELECT
       ELSE
        iterr(6) = iterr(6) + 1
        CYCLE
      ENDIF

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(struct(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- traitement du sensor
      SELECT CASE (struct(num_sat)%t_satsens%ModSensor)
      CASE (-1)
      CASE (-9)
        iterr(6) = iterr(6) + 1
        CYCLE
      CASE DEFAULT
        CALL PrintSelect(struct(num_sat)%t_satsens,num_sat,sensor)
        sensor = struct(num_sat)%t_satsens%ModSensor
      END SELECT

! --- recuperation et test du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005043)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- selection des observation en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,struct(num_sat)%t_select))) THEN
        CYCLE
      ENDIF

! --- recuperation et test des Latitude et Longitude
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(verifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! --- recuperation et controle du sous-centre d'origine
      iprodsec = ksec1(16)
      IF (iprodsec == 0 .AND. tconfig%iindice(001034) /= -1) THEN
          IF (values(j*kel+tconfig%iindice(001034)) /= RABSI ) THEN
            iprodsec = NINT(values(j*kel+tconfig%iindice(001034)))
          ENDIF
      ENDIF

      kobs = kobs + 1

! --- recuperation de l'observation
      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = iprodsec*1000000+ksec1(3)*1000+NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat
      zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007002))
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIRLN) = ktdlst(1)

      zentsup(kobs,1)   = sensor
      zentsup(kobs,2)   = iscl
      zentsup(kobs,3)   = ifov
      zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007002))   ! hauteur station
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007024))   ! sat. zenith angle
      zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005021))   ! azimuth
      zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007025))   ! solar zenith angle
      zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005022))   ! solar azimuth

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,NCIALT) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      kw0     = 0

<<<<<<< HEAD
      DO jc=0, values(j*kel+tconfig%iindice(031001)) - 1
        Tb = values(j*kel+tconfig%iindice(012063)+(jc*tconfig%ioffset(1)))
        IF (SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))),struct(num_sat)%t_select)) THEN
          IF (Tb > 50. .AND. Tb < 350.) THEN
            kw0                = kw0 + 1
            zwagon((kw0+kw),1) = Varno%rawbt
            zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))  ! numero de canal
            zwagon((kw0+kw),4) = Tb                                                             ! temperatures de brillance
            zwagon((kw0+kw),5) = 32783
          ENDIF
        ENDIF
      ENDDO
=======
      if (tconfig%iindice(031001) == -1) then              !! nouveaux mwhsx (13/03/2019)
        DO jc=0, tconfig%icheck(1) - 1
          Tb = values(j*kel+tconfig%iindice(012063)+(jc*tconfig%ioffset(1)))
          IF (SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))),struct(num_sat)%t_select)) THEN
            IF (Tb > 50. .AND. Tb < 350.) THEN
              kw0                = kw0 + 1
              zwagon((kw0+kw),1) = Varno%rawbt
              zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))  ! numero de canal
              zwagon((kw0+kw),4) = Tb ! temperatures de brillance
              zwagon((kw0+kw),5) = 32783
            ENDIF
          ENDIF
        ENDDO
      else
        DO jc=0, values(j*kel+tconfig%iindice(031001)) - 1
          Tb = values(j*kel+tconfig%iindice(012063)+(jc*tconfig%ioffset(1)))
          IF (SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))),struct(num_sat)%t_select)) THEN
            IF (Tb > 50. .AND. Tb < 350.) THEN
              kw0                = kw0 + 1
              zwagon((kw0+kw),1) = Varno%rawbt
              zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))  ! numero de canal
              zwagon((kw0+kw),4) = Tb                                                             ! temperatures de brillance
              zwagon((kw0+kw),5) = 32783
            ENDIF
          ENDIF
        ENDDO
      endif
>>>>>>> mf-CY46T1_bf.02

! --- il faut au moins un niveau correct pour valider l'observation
      IF (kw0 == 0) THEN
        kobs = kobs - 1
        iterr(7) = iterr(7) + 1
      ELSE
        kw = kw + kw0
        zent(kobs,NCINLV) = kw0
      ENDIF
    ENDDO
    struct => NULL()

IF (lhook) CALL Dr_Hook('MWRI',1,zhook_handle)

END SUBROUTINE Mwri

!**************************************************************************************************
! Subroutine/Function | Amsua
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 01/04/2006
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           14/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
!           06/12/2010 F. GUILLAUME : rajout de iprodsec (sous-centre producteur)
!           12/10/2012 L.F. MEUNIER : add Tb checking
!           04/09/2013 LF. Meunier (CNRM/GMAP/OBS) : Ajout d'un controle sur l'altitude station
!**************************************************************************************************
SUBROUTINE Amsua(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(KIND=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpim)                :: ifov,iscl,num_sat,sid_prov,inddate,iprodsec
  INTEGER(KIND=jpib)                :: kw0
  REAL(KIND=jprd)                   :: vlat, vlon, diffzen, Tb
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('AMSUA',0,zhook_handle)

  iobs0    = kobs

! - boucle sur les subsets
    DO j=0, ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        sid_prov = NINT(values(j*kel+tconfig%iindice(001007)))
        SELECT CASE (ts_amsua(sid_prov)%t_satsid%ModSid)
        CASE (-1)
          num_sat = sid_prov
        CASE (-9)
          iterr(2) = iterr(2) + 1
          CYCLE
        CASE DEFAULT
          num_sat = ts_amsua(sid_prov)%t_satsid%ModSid
          CALL PrintSelect(ts_amsua(sid_prov)%t_satsid,sid_prov)
        END SELECT
        CALL PrintSelect(ts_amsua(sid_prov)%t_select,sid_prov)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- recuperation du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005043)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- selection des observations en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,ts_amsua(sid_prov)%t_select))) THEN
        CYCLE
      ENDIF

! --- recuperation et test des Latitude et Longitude
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! --- controle de l'angle zenithal
      diffzen = ABS(values(j*kel+tconfig%iindice(007024))) -&
              & ABS(ASIN( SIN((-48.333333_JPRD+(ifov-1)*3.333333_JPRD)*(2.0_JPRD*ASIN(1.0_JPRD))/180._JPRD)&
              & *(6371229._JPRD+705000.0_JPRD)/6371229._JPRD))*180._JPRD/(2.0_JPRD*ASIN(1.0_JPRD))
      IF (diffzen > 5) THEN
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- recuperation et controle du sous-centre d'origine
      iprodsec = ksec1(16)
      IF (iprodsec == 0 .AND. values(j*kel+tconfig%iindice(001034)) /= RABSI ) THEN
        iprodsec = NINT(values(j*kel+tconfig%iindice(001034)))
      ENDIF

      kobs = kobs + 1

! --- recuperation de l'observation
      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = iprodsec*1000000+ksec1(3)*1000+NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat
      zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007001))
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIRLN) = ktdlst(1)

      zentsup(kobs,1)   = 3                  ! type de capteur
      zentsup(kobs,2)   = iscl
      zentsup(kobs,3)   = ifov
      zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007001))   ! hauteur station
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007024))   ! sat. zenith angle
      zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005021))   ! azimuth
      zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007025))   ! solar zenith angle
      zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005022))   ! solar azimuth

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,NCIALT) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      kw0     = 0

      DO jc=0,tconfig%icheck(1) - 1
        Tb = values(j*kel+tconfig%iindice(012063)+(jc*6))
        IF (SelChannels(NINT(values(j*kel+tconfig%iindice(002150)+(jc*6)))-27,ts_amsua(sid_prov)%t_select)) THEN
          IF (Tb > 100. .AND. Tb < 350.) THEN
            kw0                = kw0 + 1
            zwagon((kw0+kw),1) = Varno%rawbt
            zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(002150)+(jc*6))-27    ! numero de canal
            zwagon((kw0+kw),4) = Tb                                                 ! temperatures de brillance
            zwagon((kw0+kw),5) = 32783
          ENDIF
        ENDIF
      ENDDO

! --- il faut au moins un niveau correct pour valider l'observation
      IF (kw0 == 0) THEN
        kobs = kobs - 1
        iterr(7) = iterr(7)+1
      ELSE
        kw = kw + kw0
        zent(kobs,NCINLV) = kw0
      ENDIF
    ENDDO

IF (lhook) CALL Dr_Hook('AMSUA',1,zhook_handle)

END SUBROUTINE amsua

!**************************************************************************************************
! Subroutine/Function | Airs
! Source Filename     | bator_decodbufr_mod.F90
! Author              | D. PUECH (CNRM/GMAP/OBS)
! Creation Date       | 01/04/2006
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           14/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine et adaptation
!                                                     du mode de selection des Foc et Scl.
!           04/09/2013 LF. Meunier (CNRM/GMAP/OBS) : Ajout d'un controle sur l'altitude station
!**************************************************************************************************
SUBROUTINE Airs(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpim)                :: nbchannels,num_sat,inddate
  INTEGER(KIND=jpib)                :: iw0
  INTEGER(KIND=jpim)                :: iflag, imiss, ifl, jf, icq, ifov, iscl
  REAL(KIND=jprd)                   :: cover, vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('AIRS',0,zhook_handle)

  iobs0 = kobs

    DO j=0,ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(ts_airs(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- controle nbchannels
      IF (values(j*kel+tconfig%iindice(031002)) /= rabsi .AND. &
         & NINT(values(j*kel+tconfig%iindice(031002))) == tconfig%icheck(1)) THEN
        nbchannels = NINT(values(j*kel+tconfig%iindice(031002)))
      ELSE
        iterr(10) = iterr(10) + 1
        CYCLE
      ENDIF

! --- controle lat/lon
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! --- rejet si  5% < nebulosite < 100%
      cover = values(j*kel+tconfig%iindice(020010)) ! cloud cover (total)
!   IF ( (cover > 5).and.(cover < 100) ) THEN
!     iterr(3)=iterr(3)+1
!     CYCLE subset
!   ENDIF

! --- recuperation et test du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005043)))
        iscl = 2+((NINT(values(j*kel+tconfig%iindice(005041)))-1)/3)-(ts_airs(num_sat)%t_select%SclStart/3)+ &
             & ts_airs(num_sat)%t_select%SclJump
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- Selection des observations en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,ts_airs(num_sat)%t_select))) THEN
        CYCLE
      ENDIF

      kobs = kobs + 1

      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = 160*1000+NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') INT(values(j*kel+tconfig%iindice(001007)))
      zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007001))
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCINLV) = nbchannels
      zent(kobs,NCIRLN) = ktdlst(1)

      zentsup(kobs,1)   = cover
      zentsup(kobs,2)   = values(j*kel+tconfig%iindice(005040))  ! orbite
      zentsup(kobs,3)   = values(j*kel+tconfig%iindice(005041))  ! scan line
      zentsup(kobs,4)   = values(j*kel+tconfig%iindice(025070))  ! major frame count
      zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007001))  ! hauteur station
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007025))  ! solar zenith angle
      zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005022))  ! solar azimuth
      zentsup(kobs,8)   = values(j*kel+tconfig%iindice(002019))
      zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007024)) ! satellite zenith angle
      zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005021)) ! azimuth (bearing)
      zentsup(kobs,11)  = values(j*kel+tconfig%iindice(005043)) ! fov

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,NCIALT) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      iw0 = kw

      DO jc=0,nbchannels - 1
        kw  = kw + 1
        IF (values(j*kel+tconfig%iindice(012163)+(jc*4)) < 150. .OR. values(j*kel+tconfig%iindice(012163)+(jc*4)) > 350.) THEN
          iterr(11) = iterr(11) + 1
          kobs      = kobs - 1
          kw        = iw0
          EXIT
        ENDIF
        zwagon(kw,1) = Varno%rawbt
        zwagon(kw,2) = values(j*kel+tconfig%iindice(005042)+(jc*4))      ! numero de canal
        zwagon(kw,3) = values(j*kel+tconfig%iindice(025076)+(jc*4))      ! log-10 of temperature radiance central wavenumber
        zwagon(kw,4) = values(j*kel+tconfig%iindice(012163)+(jc*4))      ! temperatures de brillance

        iflag = NINT(values(j*kel+tconfig%iindice(033032)+(jc*4)))       ! flag qualite
        imiss = IBITS(iflag,22,1)
        ifl   = 0
        IF (iflag == 0) THEN
          ifl = 2
        ELSEIF (imiss == 1) THEN
          ifl = 1
        ELSE
          DO jf=16,22
            icq = IBITS(iflag,jf-1,1)
            ifl = IOR(ifl,ISHFT(jf-13,icq-1))
          ENDDO
          ifl = IOR(ifl,ISHFT(11,19))
        ENDIF
        zwagon(kw,5) = ifl

! rejet si  Tb(914) <= 270 K
!     IF ( (nint(zwagon(kw,2)) == 914).and.(zwagon(kw,4) <= 270.) ) THEN
!       iterr(6)=iterr(6)+1
!       kobs=kobs-1 ; kw=iw0
!       CYCLE subset
!     ENDIF

      ENDDO
    ENDDO

  IF (lhook) CALL Dr_Hook('AIRS',1,zhook_handle)

END SUBROUTINE Airs

!**************************************************************************************************
! Subroutine/Function | Geowind
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume & C. PAYAN (CNRM/GMAP/OBS)
! Creation Date       | 01/03/2005
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           14/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
!**************************************************************************************************
SUBROUTINE Geowind(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim) :: j, jc, iobs0, inddate
  INTEGER(KIND=jpim) :: nbwagons
  INTEGER(KIND=jpim) :: isatid, iprod, iprodsec, icanal, icanalcep, id_freq, ibufrtyp
<<<<<<< HEAD
  REAL(KIND=jprd)    :: zlat, zlon, qi1, qi2, qi3
  REAL(KIND=jprb)    :: zhook_handle
=======
  REAL(KIND=jprd)    :: zlat, zlon, qi_fc, rff, qi_nofc, ee
  REAL(KIND=jprd)    :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('GEOWIND',0,zhook_handle)

  nbwagons = 2_jpim
  iobs0    = kobs

  subset : DO j=0,ksup(6)-1
    isatid   = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001007))),REAL(NABSO,jprd) ) )
    iprod    = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001031))),REAL(NABSO,jprd) ) )
    iprodsec = NINT( MIN( REAL(MAX(0_jpim,ksec1(16)),jprd),REAL(NABSO,jprd) ) )
    icanal   = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(002023))),REAL(NABSO,jprd) ) )

! - recuperation et controle de la date
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! - rejet si latitude ou longitude hors sphere
    zlat  = values(j*kel+tconfig%iindice(005001))
    zlon  = values(j*kel+tconfig%iindice(006001))
    IF (ABS(zlat) > 90._jprd .OR. ABS(zlon) > 180._jprd) THEN
      iterr(5) = iterr(5)+1
      CYCLE
    ENDIF

! - rejet (sans erreur) si satid ou canal (bufr_code) non prevu et mappage sur traitement cep
    IF (.NOT.ts_geowind(isatid)%t_select%lcanal(icanal)) CYCLE
    icanalcep = ts_geowind(isatid)%t_select%icepcanal(icanal)

! - rejet si pression manquante
    IF (values(j*kel+tconfig%iindice(007004)) == rabsi) THEN
      iterr(10) = iterr(10)+1
      CYCLE
    ENDIF

! - rejet si le vent est incorrect
    IF (values(j*kel+tconfig%iindice(011001)) <  0._JPRD .OR. values(j*kel+tconfig%iindice(011001)) > 360._JPRD .OR. &
       & values(j*kel+tconfig%iindice(011002)) == rabsi) THEN
      iterr(11) = iterr(11)+1
      CYCLE
    ENDIF

! - research of bufrtyp for QI template
    ibufrtyp = ts_geowind(isatid)%t_select%qitemplate(iprod)

! - for each centre the order of QI values is different, but should be harmonized here to put the following
! - QI_fc: MPEF FC-QI
! - QI_rff: rff
! - QI_nofc: MPEF noFC-QI
! default values
    qi_fc = rabsi
    rff   = rabsi
    qi_nofc = rabsi
    ee = rabsi
    SELECT CASE (ibufrtyp)
    CASE (1_JPIM)                 !for Eumetsat's before MSG (satid<55)
      qi_fc = values(j*kel+tconfig%iindice(033007))
      qi_nofc = values(j*kel+tconfig%iindice(033007)+tconfig%ioffset(1))
    CASE (2_JPIM)                 !"NOAA" bufr type
      qi_fc = values(j*kel+tconfig%iindice(033007)+tconfig%ioffset(2))
      rff = values(j*kel+tconfig%iindice(033007)+tconfig%ioffset(3))
      qi_nofc = values(j*kel+tconfig%iindice(033007))
      ! ee concerns NESDIS only (iprod=160) or another case to create?
      IF ( SIZE(tconfig%ioffset) > 4_JPIM ) & 
       & ee = values(j*kel+tconfig%iindice(033007)+tconfig%ioffset(5))
      IF ( ee /= rabsi ) ee = 10._jprd - ee * 0.1_jprd 
    CASE (3_JPIM)                 !Tokyo and Eumetsat (from MSG(55))
      qi_fc = values(j*kel+tconfig%iindice(033007))
      rff = values(j*kel+tconfig%iindice(033007)+tconfig%ioffset(4))
      qi_nofc = values(j*kel+tconfig%iindice(033007)+tconfig%ioffset(1))
    CASE DEFAULT
      iterr(13) = iterr(13)+1
      CYCLE
    END SELECT

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSATOB
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = iprodsec*1000000+iprod*1000+(icanal*100)+NSTB87 ! icanal must be < 10
    WRITE(clsid(kobs),'(5x,i3.3)') isatid ! ident
    zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = zlat
    zent(kobs,NCILON) = zlon
    zent(kobs,NCINLV) = nbwagons
    zent(kobs,NCIRLN) = ktdlst(1)

    zentsup(kobs,1) = qi_fc                        ! QIs
    zentsup(kobs,2) = rff
    zentsup(kobs,3) = qi_nofc
    zentsup(kobs,4) = ee                           ! expected error
    zentsup(kobs,5) = iprod                        ! centre origine (from iprod)

! - Computational Method as CEP
!   IF (icanal == 1 ) icanalcep = 1
!   IF (icanal == 2 ) icanalcep = 2
!   IF (icanal == 3 ) icanalcep = 0
!   IF (icanal == 5 ) icanalcep = 5
!   IF (icanal == 7 ) icanalcep = 3

! - update of the computational Method for satellites with more than one channel per band (computational Method)
    CALL SATOBFREQ_BYNAM(NReadMode_SatobFreq,ts_geowind(isatid)%t_select%cseries, &
   &                      values(j*kel+tconfig%iindice(002153)),id_freq) ! satid, channel freq, cep id_freq
    zentsup(kobs,6) = icanalcep + 100 * id_freq                          ! comp_method@satob !have to be duplicated in sensor@hdr
    zentsup(kobs, 7) = values(j*kel+tconfig%iindice(002153))             ! chan_freq@satob
    zentsup(kobs, 8) = values(j*kel+tconfig%iindice(012071))             ! tb@satob
    zentsup(kobs, 9) = values(j*kel+tconfig%iindice(007024))             ! zenith@satob
    zentsup(kobs,10) = values(j*kel+tconfig%iindice(002028))             ! segment_size_x@satob
    zentsup(kobs,11) = values(j*kel+tconfig%iindice(002029))             ! segment_size_y@satob
    zentsup(kobs,12) = values(j*kel+tconfig%iindice(002152))             ! instdata@satob
    zentsup(kobs,13) = values(j*kel+tconfig%iindice(002163))             ! height_assignment_method@satob
    zentsup(kobs,14) = values(j*kel+tconfig%iindice(002164))             ! tracer_correlation_method@satob a/c cy36r3
    zentsup(kobs,15) = values(j*kel+tconfig%iindice(008012))             ! land_sea@satob a/c cy36r3

    DO jc=1,nbwagons
      kw = kw + 1
      IF (jc == 1) THEN
        zwagon(kw,1) = Varno%u
        zwagon(kw,2) = values(j*kel+tconfig%iindice(007004))      ! pression
        zwagon(kw,3) = values(j*kel+tconfig%iindice(011002))      ! ff
        zwagon(kw,4) = values(j*kel+tconfig%iindice(011001))      ! dd
        zwagon(kw,5) = 2063                 ! iflg
      ELSE IF (jc == 2) THEN
        zwagon(kw,1) = Varno%t
        zwagon(kw,2) = values(j*kel+tconfig%iindice(007004))      ! pression
        zwagon(kw,4) = values(j*kel+tconfig%iindice(012071))      ! t
        zwagon(kw,5) = 2063                 ! iflg
      ENDIF
    ENDDO
  ENDDO subset

  IF (lhook) CALL Dr_Hook('GEOWIND',1,zhook_handle)

END SUBROUTINE Geowind

!**************************************************************************************************
! Subroutine/Function | Sev
! Source Filename     | bator_decodbufr_mod.F90
! Author              | T. MONTMERLE (CNRM/GMAP/OBS)
! Creation Date       | 01/02/2005
!--------------------------------------------------------------------------------------------------
! Description : MSG/Seviri Clear Sky Radiances data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           01/02/2005 D. PUECH (CNRM/GMAP/OBS)     : adaptation au format standard de decodage
!                                                     et odb.
!           01/04/2007 P. MOLL  (CNRM/GMAP/OBS)     : ajout controle angle zenithal et tb
!           18/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine.
!           26/06/2012 F. Guillaume (CNRM/GMAP/OBS) : preparation pour les donnees GOES.
!           04/09/2013 LF. Meunier (CNRM/GMAP/OBS)  : Ajout d'un controle sur l'altitude station
!           15/02/2016 F. Guillaume (CNRM/GMAP/OBS) : adaptation himawari-8 
!**************************************************************************************************
SUBROUTINE Sev(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

! Declarations
!--------------
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpib)                :: kw0
  INTEGER(KIND=jpim)                :: inddate, num_sat, NumOdbChannel, sensor, NombreOdbChan
  REAL(KIND=jprd)                   :: vlat, vlon, Tb
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('SEV',0,zhook_handle)

  iobs0      = kobs

  subset : DO j=0,ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(ts_seviri(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! - controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! - recuperation et controle de la date
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),Tabslots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! - controle angle zenithal
    IF (values(j*kel+tconfig%iindice(007024)) >= 75._jprd) THEN
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- traitement du sensor
    sensor = 21
    SELECT CASE (ts_seviri(num_sat)%t_satsens%ModSensor)
      CASE (-1)
      CASE (-9)
        iterr(6) = iterr(6) + 1
        CYCLE
      CASE DEFAULT
        CALL PrintSelect(ts_seviri(num_sat)%t_satsens,num_sat,sensor)
        sensor = ts_seviri(num_sat)%t_satsens%ModSensor
    END SELECT

!    IF (kobs == 1000) THEN
!      WRITE(batout,*) "*** Exemple de donnees lues : "
!      WRITE(batout,*) '*** Lon:',vlon,' Lat:',vlat
!      DO jc=0,tconfig%icheck(1) - 1
!        WRITE(batout,*) '*** Canal 1: Tb:',values(j*kel+tconfig%iindice(012063)+jc*8), &
!                        &  ' Cld free:',values(j*kel+tconfig%iindice(020082)+jc*5), &
!                        &  ' Freq:',values(j*kel+tconfig%iindice(002153)+jc*8)
!      ENDDO
!    ENDIF

    kobs = kobs + 1

! - Sat Id
    WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! ident

! - En-tete
    zent(kobs,NCIOTP) = NSATEM
    zent(kobs,NCIRFL) = 111111
!   zent(kobs,NCIOCH) = 211*1000+NGTHRB
    zent(kobs,NCIOCH) = NINT(values(j*kel+tconfig%iindice(001031))) * 1000 + 210
    zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(010002))  ! hauteur station
    zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCINLV) = 0
    zent(kobs,NCILAT) = vlat               ! Latitude
    zent(kobs,NCILON) = vlon               ! Longitude

! - En-tete supplementaire (former 200 lines)
    zentsup(kobs,1) = sensor                   ! sensor
    zentsup(kobs,5) = values(j*kel+tconfig%iindice(010002)) ! hauteur station
    zentsup(kobs,6) = values(j*kel+tconfig%iindice(007024)) ! satellite zenith angle
    zentsup(kobs,9) = values(j*kel+tconfig%iindice(007025)) ! solar zenith angle

    IF (zent(kobs,ncialt) < SATMINALTI) THEN
      zent(kobs,NCIALT) = rabso
      zentsup(kobs,5)   = rabso
    ENDIF

! - Wagons
    NombreOdbChan = 0
    NumOdbChannel = 0
    kw0 = kw
    DO jc=0, ts_seviri(num_sat)%t_select%NbChannels - 1
      Tb = values(j*kel+tconfig%iindice(012063)+(jc*tconfig%ioffset(2)))
      IF (SelChannels((jc+1),TS_seviri(num_sat)%t_select)) THEN
        IF (Tb < 150. .OR. Tb > 350.) THEN
          SELECT CASE(num_sat)
          CASE(173)
            iterr(11)     = iterr(11) + 1
            NumOdbChannel = NumOdbChannel + 1
          CASE DEFAULT
            iterr(11)     = iterr(11) + 1
            kw = kw0
            kobs = kobs - 1
            CYCLE subset
          END SELECT
        ELSE
          NombreOdbChan     = NombreOdbChan + 1
          NumOdbChannel     = NumOdbChannel + 1
          zent(kobs,NCINLV) = NombreOdbChan
          kw                = kw + 1
          zwagon(kw,1)      = Varno%rawbt
          zwagon(kw,2)      = NumOdbChannel                                                 ! numero de canal in Odb
          zwagon(kw,3)      = values(j*kel+tconfig%iindice(020082)+(jc*tconfig%ioffset(1))) ! Amount of cloud free
          zwagon(kw,4)      = Tb                                                            ! temperatures de brillance
          zwagon(kw,5)      = 0
        ENDIF
      ENDIF
    ENDDO
    IF (kw == kw0) kobs = kobs - 1
  ENDDO subset

  IF (lhook) CALL Dr_Hook('SEV',1,zhook_handle)

END SUBROUTINE Sev

!**************************************************************************************************
! Subroutine/Function | Qscat
! Source Filename     | bator_decodbufr_mod.F90
! Author              | D. PUECH & C. PAYAN (CNRM/GMAP/OBS)
! Creation Date       |
!--------------------------------------------------------------------------------------------------
! Description :
!           ECMWF pre-processing Qscat product decoding (iprod=98), OSI-SAF SWDP product handling (Harmonie requirement).
!             WARNING: check the param.cfg before to switch between the both products.
!--------------------------------------------------------------------------------------------------
! History :
!           18/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine.
! Modifications :
!           05/02/2012 C. Payan (CNRM/GMAP/OBS) : English comments, clean the use of llreorder (now
!             independent of llmkcmarpl), OSI-SAF SWDP product handling (to test with true data),
!             get around a bug on MLE values in OSI SAF product (with data processed before 05/02/2013)
!**************************************************************************************************
SUBROUTINE Qscat(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim),PARAMETER :: jpmxwbodies=144
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, jmxwind, inc, inbwbodies
  INTEGER(KIND=jpim)                :: ilev, iflag, iobs0, iprod, isatid, inddate, nbwsolbufr
  INTEGER(KIND=jpib)                :: iw0
  INTEGER(KIND=jpim) ,DIMENSION(0:jpmxwbodies-1)   :: idxord
  REAL(KIND=jprd)                   :: vlat, vlon, zff, zdd, zu, zv
  REAL(KIND=jprd)    ,DIMENSION(0:jpmxwbodies-1)   :: zddtab ,zwmletab
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  LOGICAL                           :: llmkcmarpl, llreorder

  IF (lhook) CALL Dr_Hook('QSCAT',0,zhook_handle)

  inbwbodies = tconfig%icheck(1)    ! max nb of wind bodies per obs
  iflag      = 15   ! body quality flag (3 in 1) and (3 in 3)
  iobs0      = kobs
! note: Qscat is supposed to decode only one Code Type (NSCAT5 for Qscat data)
!   So, llmkcmarpl and llreorder may be defined out the subset loop
  llmkcmarpl = LMKCMARPL(NSCAT5SQ,NSCATTSQ) !Qscat
  llreorder  = LSCAT_REORDER(NSCAT5SQ) !tune the call to SortScatIdx

  DO j=0,ksup(6)-1

! some initializations before to read the subset
    idxord(:)   = (/(jc,jc=0,jpmxwbodies-1)/) !by default, idxord(jc)=jc

! - lat/lon checking
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! - date retrieval and checking
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSCATT
    zent(kobs,NCIRFL) = 11111
    iprod = ksec1(3)
    zent(kobs,NCIOCH) = iprod*1000+NSCAT5   ! iprod=98 (ECMWF if home-made pre-processing)/iprod=99 (OSI-SAF product)
    isatid= NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001007))),REAL(NABSO,jprd) ) ) ! ident
    WRITE(clsid(kobs),'(5x,i3.3)') isatid ! ident
    zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIRLN) = ktdlst(1) ! bufr type code
    zentsup(kobs,1)   = 313       ! QSCAT sensor
    zentsup(kobs,3)   = values(j*kel+tconfig%iindice(006034))  ! cell number
    if(iprod/=98) zentsup(kobs,2) = values(j*kel+tconfig%iindice(021109))  ! cell quality flag
    zentsup(kobs,4) = 0 ! home-made cell quality flag default value
    if(iprod==98) zentsup(kobs,4) = values(j*kel+tconfig%iindice(021109))  ! home-made pre-processing cell quality flag
    nbwsolbufr        = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(021101))),REAL(NABSO,jprd) ) )
    zentsup(kobs,5)   = nbwsolbufr  ! number of vector ambiguities

! - Qscat bodies, in short:
! - (ddamb,ffamb)=(111,112) ,(uamb,vamb)=(125,124)
! - IF(llmkcmarpl), we need exactly 4*((111,112),(125,124))
! - else at the maximum 4*(125,124)
    iw0  = kw
    ilev = 0

    IF ((nbwsolbufr >= 1.AND. inbwbodies >= nbwsolbufr) .OR. llmkcmarpl) THEN
!there is wind data to process
      IF (llmkcmarpl) THEN
        jmxwind = inbwbodies
      ELSE
        jmxwind = nbwsolbufr
      ENDIF
      IF (jmxwind > jpmxwbodies) CALL Abor1('** ERROR Qscat : number wind solutions > number supported')
      inc  = 5
      IF (inbwbodies > 2.AND.llreorder.AND..NOT.llmkcmarpl) THEN
        zddtab(:)   = rabsi
        zwmletab(:) = rabsi
        zddtab(0:inbwbodies-1)   = &
         & values((/(j*kel+jc,jc=tconfig%iindice(011011),tconfig%iindice(011011)+(inbwbodies-1)*inc,inc)/))
        zwmletab(0:inbwbodies-1) = &
         & ABS(values((/(j*kel+jc,jc=tconfig%iindice(021104),tconfig%iindice(021104)+(inbwbodies-1)*inc,inc)/)))
!CP get around hereafter a bug in the OSI-SAF SWDP product on MLE values filling when values are high
!  (327.66 is the highest permitted value in the fix) else SortScatIdx will abort.
!  Fixed for data PROCESSED by SWDP (offline) 05/02/2013 onwards.
        WHERE(zddtab(0:inbwbodies-1)>=0._jprd.AND.zddtab(0:inbwbodies-1)<=360._jprd) &
         &  zwmletab(:)=MIN(zwmletab(:),327.66_jprd)
!CPend get around
        CALL SortScatIdx(nbwsolbufr,zddtab(0:inbwbodies-1),zwmletab(0:inbwbodies-1),rabsi,idxord(0:jmxwind-1))
        idxord(0:jmxwind-1)=idxord(0:jmxwind-1)-1 !because in BUFR's world, idx begins at 0
      ENDIF

      DO jc=0,jmxwind - 1
        zu  = rabsi
        zv  = rabsi             ! remains to RABSI if llmkcmarpl: computed in screening from (dd,ff)
        zff = values(j*kel+tconfig%iindice(011012)+(idxord(jc)*inc))
        zdd = values(j*kel+tconfig%iindice(011011)+(idxord(jc)*inc))
        IF (.NOT.llmkcmarpl) THEN
          IF (zff<0._jprd .OR. zff>200._jprd) CYCLE
          IF (zdd<0._jprd .OR. zdd>360._jprd) CYCLE
          CALL uvcom(zdd,zff,zu,zv)
        ENDIF
        IF (llmkcmarpl) THEN
          kw           = kw + 1
          ilev         = ilev + 2
          zwagon(kw,1) = Varno%dd
          zwagon(kw,2) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))  ! mle residual - invresid
          zwagon(kw,4) = zdd                                             ! dd en deg dans llmkcmarpl
          zwagon(kw,5) = iflag
          kw           = kw + 1
          zwagon(kw,1) = Varno%ff
          zwagon(kw,2) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))  ! mle residual - invresid
          zwagon(kw,4) = zff                                             ! ff
          zwagon(kw,5) = iflag
        ENDIF
        kw           = kw + 1
        ilev         = ilev + 2
        zwagon(kw,1) = Varno%scatu
        zwagon(kw,2) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))     ! mle residual - invresid
        zwagon(kw,4) = zu                                                 ! zonal wind
        IF (zu /= rabsi) zwagon(kw,5) = iflag
        kw           = kw + 1
        zwagon(kw,1) = Varno%scatv
        zwagon(kw,2) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))     ! mle residual - invresid
        zwagon(kw,4) = zv                                                 ! meridional wind
        IF (zv /= rabsi) zwagon(kw,5) = iflag
      ENDDO
    ENDIF

    IF ( ilev == 0 ) THEN
      iterr(7) = iterr(7) + 1
      kobs     = kobs - 1
      kw       = iw0
    ELSE
      zent(kobs,NCINLV)=ilev
    ENDIF
  ENDDO

  IF (lhook) CALL Dr_Hook('QSCAT',1,zhook_handle)

END SUBROUTINE Qscat

!**************************************************************************************************
! Subroutine/Function | Kuscat
! Source Filename     | bator_decodbufr_mod.F90
! Author              | C. PAYAN (CNRM/GMAP/OBS)
! Creation Date       | 03/03/2011 for cy37t1
!--------------------------------------------------------------------------------------------------
! Description :
!           OSCAT OSI-SAF product decoding, ECMWF pre-processing handling (iprod=98)
!--------------------------------------------------------------------------------------------------
! History :
!           03/03/2011 C. Payan (CNRM/GMAP/OBS) : from Qscat routine (very close template)
! Modifications :
!           05/02/2012 C. Payan (CNRM/GMAP/OBS) : English comments, clean the use of llreorder (now
!             independant of llmkcmarpl), product from ECMWF pre-processing handling
!             get around a bug on MLE values in OSI SAF product (with data processed before 07/02/2013)
!           21/02/2014 C. Payan (CNRM/GMAP/OBS) : offset from param.cfg introduced 
!             base 40_op1.02, targets 03 + 40_t1.05
!**************************************************************************************************
SUBROUTINE Kuscat(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim),PARAMETER :: jpmxwbodies=144
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, jmxwind, inc, inbwbodies
  INTEGER(KIND=jpim)                :: ilev, iflag, iobs0, inddate, nbwsolbufr
  INTEGER(KIND=jpib)                :: iprod, isatid, idate
  INTEGER(KIND=jpib)                :: iw0
  INTEGER(KIND=jpim) ,DIMENSION(0:jpmxwbodies-1)   :: idxord
  REAL(KIND=jprd)                   :: vlat, vlon, zff, zdd, zu, zv
  REAL(KIND=jprd)    ,DIMENSION(0:jpmxwbodies-1)   :: zddtab ,zwmletab
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  LOGICAL                           :: llmkcmarpl, llreorder

  IF (lhook) CALL Dr_Hook('KUSCAT',0,zhook_handle)

  inbwbodies = tconfig%icheck(1)    ! max nb of wind bodies per obs
  iflag      = 15   ! body quality flag (3 in 1) and (3 in 3)
  iobs0      = kobs
! note: Kuscat is supposed currently to decode only one Code Type (NSCAT6 for Oscat data)
!   if a new platform has an other codetype, llmkcmarpl and llreorder must be defined in
!   subset loop, from LMKCMARPL/LSCAT_REORDER values and a-priori from satid value from BUFR file (see Ascat routine)
  llmkcmarpl = LMKCMARPL(NSCAT6SQ,NSCATTSQ) !Oscat
  llreorder  = LSCAT_REORDER(NSCAT6SQ) !tune the call to SortScatIdx

  DO j=0,ksup(6)-1

! some initializations before to read the subset
    idxord(:)   = (/(jc,jc=0,jpmxwbodies-1)/) !by default, idxord(jc)=jc

! - lat/lon checking
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! - date retrieval and checking
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSCATT
    zent(kobs,NCIRFL) = 11111
    iprod = ksec1(3)
    zent(kobs,NCIOCH) = ksec1(4)*100000+iprod*1000+NSCAT6   ! iprodsec+iprod+codetype !TOCH
    isatid= NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001007))),REAL(NABSO,jprd) ) ) ! ident
<<<<<<< HEAD
    if(isatid==990) isatid=JPHHY2A !990 temporary dummy KNMI satid for HY2A !CP to remove later
    if(isatid==991) isatid=JPRISS  !991 temporary dummy KNMI satid for ISS (until 31/03/2015) !CP to remove later
=======
>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(5x,i3.3)') isatid ! ident
    idate = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIDAT) = idate
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIRLN) = ktdlst(1) ! bufr type code
    zentsup(kobs,1)   = -9        ! undefined value for sensor
<<<<<<< HEAD
    if(ANY(isatid==(/JPOOCEANSAT2,JPOSCATSAT1/))) zentsup(kobs,1) = 288 !OSCAT sensor
    if(isatid==JPHHY2A) zentsup(kobs,1) = 686 !HSCAT sensor
=======
    if(ANY(isatid==(/JPOOCEANSAT2,JPOSCATSAT1,JPOOCEANSAT3/))) zentsup(kobs,1) = 288 !OSCAT sensor
    if(ANY(isatid==(/JPHHY2A,JPHHY2B/))) zentsup(kobs,1) = 686 !HSCAT sensor
>>>>>>> mf-CY46T1_bf.02
    if(isatid==JPRISS)  zentsup(kobs,1) = 314 !RSCAT sensor
    zentsup(kobs,2)   = values(j*kel+tconfig%iindice(021109))  ! cell quality flag
    zentsup(kobs,3)   = values(j*kel+tconfig%iindice(006034))  ! cell number
    zentsup(kobs,4)   = 0   ! home-made cell quality flag default value
    if(iprod==98) zentsup(kobs,4) = values(j*kel+tconfig%iindice(021109))  ! home-made pre-processing cell quality flag !TOCH
    nbwsolbufr        = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(021101))),REAL(NABSO,jprd) ) )
    zentsup(kobs,5)   = nbwsolbufr  ! number of vector ambiguities

! - Oscat bodies, in short:
! - (ddamb,ffamb)=(111,112) ,(uamb,vamb)=(125,124)
! - IF(llmkcmarpl), we need exactly 4*((111,112),(125,124))
! - else at the maximum 4*(125,124)
    iw0  = kw
    ilev = 0

    IF ((nbwsolbufr >= 1.AND. inbwbodies >= nbwsolbufr) .OR. llmkcmarpl) THEN
!there is wind data to process
      IF (llmkcmarpl) THEN
        jmxwind = inbwbodies
      ELSE
        jmxwind = nbwsolbufr
      ENDIF
      IF (jmxwind > jpmxwbodies) CALL Abor1('** ERROR Kuscat : number wind solutions > number supported')
      inc  = tconfig%ioffset(1)
      IF (inbwbodies > 2.AND.llreorder.AND..NOT.llmkcmarpl) THEN
        zddtab(:)   = rabsi
        zwmletab(:) = rabsi
        zddtab(0:inbwbodies-1)   = &
         & values((/(j*kel+jc,jc=tconfig%iindice(011011),tconfig%iindice(011011)+(inbwbodies-1)*inc,inc)/))
        zwmletab(0:inbwbodies-1) = &
         & ABS(values((/(j*kel+jc,jc=tconfig%iindice(011053),tconfig%iindice(011053)+(inbwbodies-1)*inc,inc)/)))
!CP get around hereafter a bug in the OSI-SAF ODWP product on MLE values filling when values are high
!  (327.66 is the highest permitted value in the fix) else SortScatIdx will abort.
!  Fixed for data PROCESSED by OWDP 06/02/2013 onwards.
        IF(iprod==99_jpim.AND.isatid==421_jpim.AND.idate<20130207_jpim) &
         & WHERE(zddtab(0:inbwbodies-1)>=0._jprd.AND.zddtab(0:inbwbodies-1)<=360._jprd) &
         & zwmletab(:)=MIN(zwmletab(:),327.66_jprd)
!CPend get around
        CALL SortScatIdx(nbwsolbufr,zddtab(0:inbwbodies-1),zwmletab(0:inbwbodies-1),rabsi,idxord(0:jmxwind-1))
        idxord(0:jmxwind-1)=idxord(0:jmxwind-1)-1 !because in BUFR's world, idx begins at 0
      ENDIF

      DO jc=0,jmxwind - 1
        zu  = rabsi
        zv  = rabsi             ! remains to RABSI if llmkcmarpl: computed in screening from (dd,ff)
        zff = values(j*kel+tconfig%iindice(011012)+(idxord(jc)*inc))
        zdd = values(j*kel+tconfig%iindice(011011)+(idxord(jc)*inc))
        IF (.NOT.llmkcmarpl) THEN
          IF (zff<0._jprd .OR. zff>200._jprd) CYCLE
          IF (zdd<0._jprd .OR. zdd>360._jprd) CYCLE
          CALL uvcom(zdd,zff,zu,zv)
        ENDIF
        IF (llmkcmarpl) THEN
          kw           = kw + 1
          ilev         = ilev + 2
          zwagon(kw,1) = Varno%dd
          zwagon(kw,2) = values(j*kel+tconfig%iindice(011053)+(idxord(jc)*inc))  ! mle residual - invresid
          zwagon(kw,3) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))  ! likelihood producteur
          zwagon(kw,4) = zdd                                             ! dd in deg if llmkcmarpl
          zwagon(kw,5) = iflag
          kw           = kw + 1
          zwagon(kw,1) = Varno%ff
          zwagon(kw,2) = values(j*kel+tconfig%iindice(011053)+(idxord(jc)*inc))  ! mle residual - invresid
          zwagon(kw,3) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))  ! likelihood producteur
          zwagon(kw,4) = zff                                             ! ff
          zwagon(kw,5) = iflag
        ENDIF
        kw           = kw + 1
        ilev         = ilev + 2
        zwagon(kw,1) = Varno%scatu
        zwagon(kw,2) = values(j*kel+tconfig%iindice(011053)+(idxord(jc)*inc))    ! mle residual - invresid
        zwagon(kw,3) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))    ! likelihood producteur
        zwagon(kw,4) = zu                                                ! zonal wind
        IF (zu /= rabsi) zwagon(kw,5) = iflag
        kw           = kw + 1
        zwagon(kw,1) = Varno%scatv
        zwagon(kw,2) = values(j*kel+tconfig%iindice(011053)+(idxord(jc)*inc))     ! mle residual - invresid
        zwagon(kw,3) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc))     ! likelihood producteur
        zwagon(kw,4) = zv                                                ! meridional wind
        IF (zv /= rabsi) zwagon(kw,5) = iflag
      ENDDO
    ENDIF

    IF ( ilev == 0 ) THEN
      iterr(7) = iterr(7) + 1
      kobs     = kobs - 1
      kw       = iw0
    ELSE
      zent(kobs,NCINLV)=ilev
    ENDIF
  ENDDO

  IF (lhook) CALL Dr_Hook('KUSCAT',1,zhook_handle)

END SUBROUTINE Kuscat

!**************************************************************************************************
! Subroutine/Function | Gprso
! Source Filename     | bator_decodbufr_mod.F90
! Author              | D. PUECH & P. POLI (CNRM/GMAP/OBS)
! Creation Date       | 01/04/2006
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           24/08/2006 P. POLI : Added gross QC checks on all variables,
!                                each level = one observation with one body
!           07/09/2006 P. POLI : Added reading of refractivity and height, geoid undulation, and
!                                QC flag
!           27/10/2006 P. POLI : Added option to deactivate tangent point drift
!           09/11/2006 P. POLI : Added options to screen out suspicious data
!           06/03/2007 P. POLI : Changed where impact parameter and altitude are stored.
!                                Add geoid undulation.
!           12/03/2007 P. POLI : For lat/lon profile, use either lowest level or profile report
!           14/03/2007 P. POLI : Added temperature vs geop. hght.
!           15/03/2007 P. POLI : Added QC checks on ref, hght, temp, geop hght
!           18/04/2007 P. POLI : Remove bending angle observations equal to 0.
!           18/04/2007 P. POLI : Removed print * instructions
!           11/12/2007 P. POLI : Throw out profiles with confidence < 100%
!           05/06/2008 P. POLI : Adaptations for METOP GRAS
!           18/08/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine.
!           30/03/2010 N. SAINT-RAMOND : correctif dans le test de code qualite
!           28/11/2011 F. Guillaume : remise en forme + correctif sur la prise en compte des
!                                     temperature + correctifs sur calculs dn/dz et d2n/dz2
!           07/03/2018 F. Guillaume : get satellite instrument (sensor) 
!**************************************************************************************************
SUBROUTINE Gpsro(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: inddate, satid, iprofile_qc, nblevels, nblevels_bending, nbfreqs, &
                                                    & isoundingid, sensor, IQC1, IQC2, IQC3
!  INTEGER(KIND=jpim), DIMENSION(6)                 :: t_date
  LOGICAL, DIMENSION(NbGpsroMaxLevels)             :: lqc2, lqc3
  REAL(KIND=jprd), DIMENSION(NbGpsroMaxLevels)     :: dndz, d2ndz2
  INTEGER(KIND=jpim)                               :: i, j, k, jump, jump0, jump1, jump2, iobs0, iw0, jw, jw0
  REAL(KIND=jprd)                                  :: vlat, vlon, vlat_prof, vlon_prof, vlat_level, vlon_level, &
                                                    & zprofile_confidence, geoid_undulation, earth_radius_curvature, &
                                                    & azimuth
  REAL(KIND=jprd)                                  :: fmean, impact, bending, refractivity, height, temperature, &
                                                    & geopotentiel
  LOGICAL                                          :: l_tempe, l_refrac, l_fmean
  REAL(KIND=jprd)                                  :: zhook_handle

! ll_applyqc1: IF set, retains only data with z_start < 10 km
! ll_applyqc2: IF set, retains only data with dn/dz_minabove > -50 km-1
!                              and dn/dz < -0.001 and dn/dz/=0
! ll_applyqc3: IF set, retains only data with d2n/dz2_minabove >= -100. km-2
!                              and d2n/dz2_maxabove <= +100. km-2

  IF (lhook) CALL Dr_Hook('GPSRO',0,zhook_handle)

  l_tempe      = .TRUE.
  l_refrac     = .TRUE.
  iobs0        = kobs
  isoundingid  = 0

  subset : DO j=0,ksup(6)-1

! - get satid
    satid = NINT(values(j*kel+tconfig%iindice(001007)))

! - get satellite instrument
    sensor = NINT(values(j*kel+tconfig%iindice(002019)))

! - get and check per cent confidence (must be 100%)
    zprofile_confidence = values(j*kel+tconfig%iindice(033007))
    IF (zprofile_confidence <= 99.9) THEN
      iterr(31) = iterr(31) + 1
      CYCLE subset
    ENDIF

! - QC: remove the following:
! - profiles marked as bad (either at top level, or during
! - bending angle processing, or during excess phase processing)
! - profiles which are in fact "background"
    iprofile_qc       = NINT(values(j*kel+tconfig%iindice(033039)))
    IF (IBITS(iprofile_qc,15,1) == 1) iterr(32) = iterr(32) + 1  ! non nominal quality
    IF (IBITS(iprofile_qc,12,1) == 1) iterr(33) = iterr(33) + 1  ! Excess Phase processing non nominal
    IF (IBITS(iprofile_qc,11,1) == 1) iterr(34) = iterr(34) + 1  ! Bending Angle processing non nominal
    IF (IBITS(iprofile_qc, 1,1) == 1) iterr(35) = iterr(35) + 1  ! Background (i.e. not retrieved) profile present
    IF (IAND(38914,iprofile_qc) /= 0) THEN
      CYCLE subset
    ENDIF

! - get and QC nblevels_bending
    nblevels_bending = NINT(values(j*kel+tconfig%iindice(031002)))
    nblevels         = MIN(nblevels_bending,NbGpsroMaxLevels)
    IF (nblevels == NbGpsroMaxLevels) iterr(11) = iterr(11) + (nblevels_bending - NbGpsroMaxLevels)
    IF (nblevels < 1) THEN
      iterr(18) = iterr(18) + 1
      CYCLE subset
    ENDIF

! - recuperation et controle de la QC date
!    t_date(:) = 0
    inddate = tconfig%iindice(004001)
!    t_date(1:6) = INT(values(j*kel+inddate:j*kel+inddate+5))
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE subset
    ENDIF

! - initialisation des sauts
    jump  = tconfig%iindice(031002)+j*kel
    jump1 = 0
    DO i=1,nblevels_bending
      jump1 = jump1 + tconfig%ioffset(4) + NINT(values(jump1+jump+4))*tconfig%ioffset(5) + 1
    ENDDO
    jump1 = jump + jump1 + 1                                      ! delayed replication position for refractivity
    jump2 = jump1 + NINT(values(jump1)) * tconfig%ioffset(9) + 1  ! delayed replication position for temperature

! - logiques sur refractivity and temperature
    IF (NINT(values(jump1)) == nblevels_bending) THEN
      l_refrac  = .TRUE.
    ELSE
      SELECT CASE (NINT(values(jump1)))
      CASE (0)
        l_refrac  = .FALSE.
        iterr(20) = iterr(20) + 1
      CASE DEFAULT
        l_refrac  = .FALSE.
        iterr(21) = iterr(21) + 1
      END SELECT
    ENDIF
    IF (NINT(values(jump2)) == nblevels_bending) THEN
      l_tempe   = .TRUE.
    ELSE
      SELECT CASE (NINT(values(jump2)))
      CASE (0)
        l_tempe   = .FALSE.
        iterr(26) = iterr(26) + 1
      CASE DEFAULT
        l_tempe   = .FALSE.
        iterr(27) = iterr(27) + 1
      END SELECT
    ENDIF

! - controle lat/lon
    vlat_prof = values(jump + tconfig%ioffset(1)) ! lowest level's lat
    vlon_prof = values(jump + tconfig%ioffset(2)) ! lowest level's lon
    IF (ABS(vlat_prof) > 90. .OR. ABS(vlon_prof) > 180.) THEN
      vlat_prof = values(j*kel+tconfig%iindice(005001)) ! profile's lat
      vlon_prof = values(j*kel+tconfig%iindice(006001)) ! profile's lon
      IF (ABS(vlat_prof) > 90. .OR. ABS(vlon_prof) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE subset
      ENDIF
    ENDIF

    isoundingid            = isoundingid + 1

! - recuperation et controle de Geoid undulation & Earth s local radius of curvature
    geoid_undulation       = values(j*kel+tconfig%iindice(010036))
    earth_radius_curvature = values(j*kel+tconfig%iindice(010035))
    IF (ABS(geoid_undulation) > 200._jprd .OR. &
      & earth_radius_curvature < 6250.E3_jprd .OR. earth_radius_curvature > 6450.E3_jprd) THEN
      iterr(14) = iterr(14) + 1
      CYCLE subset
    ENDIF

    jump0 = 0
    iw0   = kw

    levels : DO i=0, nblevels-1
      azimuth = values(jump+jump0+tconfig%ioffset(3))
      nbfreqs = NINT(values(jump+jump0+tconfig%ioffset(4)))
      IF (nbfreqs >= 1) THEN
        IF ( .NOT. llignore_tpd) THEN
          vlat_level = values(jump+jump0+tconfig%ioffset(1))
          vlon_level = values(jump+jump0+tconfig%ioffset(2))
          IF (ABS(vlat_level) > 90. .OR. ABS(vlon_level) > 180.) THEN
            iterr(13) = iterr(13) + 1
            jump0     = jump0 + tconfig%ioffset(4) + NINT(values(jump0+jump+4))*tconfig%ioffset(5) + 1
            CYCLE levels
          ELSE
            vlat = vlat_level
            vlon = vlon_level
          ENDIF
        ELSE
          vlat = vlat_prof
          vlon = vlon_prof
        ENDIF
        l_fmean = .FALSE.
        DO k=0, nbfreqs-1
          fmean   = values(jump+jump0+tconfig%ioffset(4)+k*tconfig%ioffset(5)+tconfig%ioffset(6))
          IF (fmean == 0.) THEN
            impact  = values(jump+jump0+tconfig%ioffset(4)+k*tconfig%ioffset(5)+tconfig%ioffset(7))
            bending = values(jump+jump0+tconfig%ioffset(4)+k*tconfig%ioffset(5)+tconfig%ioffset(8))
            l_fmean = .TRUE.
          ENDIF
        ENDDO
        IF (l_refrac) THEN
          refractivity = values(jump1+i*tconfig%ioffset(9)+tconfig%ioffset(11))
          height       = MAX(1.0_jprd,values(jump1+i*tconfig%ioffset(9)+tconfig%ioffset(10)))
        ENDIF
        IF (l_tempe) THEN
          temperature  = values(jump2+i*tconfig%ioffset(12)+tconfig%ioffset(13))
          geopotentiel = values(jump2+i*tconfig%ioffset(12)+tconfig%ioffset(14))
        ENDIF
      ELSE
        iterr(19) = iterr(19) + 1
        jump0     = jump0 + tconfig%ioffset(4) + NINT(values(jump0+jump+4))*tconfig%ioffset(5) + 1
        CYCLE levels
      ENDIF

      jump0 = jump0 +tconfig%ioffset(4) + NINT(values(jump0+jump+4))*tconfig%ioffset(5) + 1

      IF (.NOT.l_fmean) THEN
        iterr(17) = iterr(17) + 1
        CYCLE levels
      ENDIF
      IF (impact < 6200.E3_jprd .OR. impact > 6600.E3_jprd) THEN
        iterr(15) = iterr(15) + 1
        CYCLE levels
      ENDIF
      IF (bending <= 0._jprd .OR. bending > 6.E-2_jprd) THEN
        iterr(16) = iterr(16) + 1
        CYCLE levels
      ENDIF

      kobs = kobs + 1
      kw   = kw + 1

      zent(kobs,NCIOTP) = NLIMB
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = NGPSRO
      WRITE(clsid(kobs),'(5x,i3.3)') satid
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCIRLN) = ktdlst(1)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCINLV) = 1

      zentsup(kobs,1) = earth_radius_curvature
      zentsup(kobs,2) = azimuth
      zentsup(kobs,3) = REAL(isoundingid,jprd)
      zentsup(kobs,4) = REAL(iprofile_qc,jprd)
      zentsup(kobs,5) = geoid_undulation
      zentsup(kobs,6) = sensor

      zwagon(kw,1) = Varno%bend_angle
      zwagon(kw,2) = impact
      zwagon(kw,4) = bending
      IF (l_refrac) THEN
        IF (height < 0._jprd .OR. height > 1.E5_jprd .OR. refractivity < 0._jprd .OR. refractivity > 500._jprd) THEN
          iterr(28) = iterr(28) + 1
        ELSE
          zwagon(kw,3) = height
          zwagon(kw,7) = refractivity
        ENDIF
        IF (ll_applyqc1 .AND. zwagon(iw0+1,3) >= 10.0E3_jprd) THEN
          IQC1            = NINT(zentsup(kobs,4),jpim)
          IQC1            = IBSET(IQC1,16)
          zentsup(kobs,4) = REAL(IQC1,jprd)
          IF (kw == iw0+1) iterr(23) = iterr(23) + 1
        ENDIF
        IF (l_tempe) THEN
          IF (temperature < 150._jprd .OR. temperature > 350._jprd) THEN
            iterr(29) = iterr(29) + 1
          ELSE
            zwagon(kw,8) = temperature
          ENDIF
          IF (geopotentiel < 0. .OR. geopotentiel > 8.E4) THEN
            iterr(30) = iterr(30) + 1
          ELSE
            zwagon(kw,9) = geopotentiel
          ENDIF
        ENDIF
      ELSE
        IF (ll_applyqc2) THEN
          IQC2            = NINT(zentsup(kobs,4),jpim)
          IQC2            = IBSET(IQC2,17)
          zentsup(kobs,4) = REAL(IQC2,jprd)
          iterr(36)        = iterr(36) + 1
        ENDIF
        IF (ll_applyqc3) THEN
          IQC3            = NINT(zentsup(kobs,4),jpim)
          IQC3            = IBSET(IQC3,18)
          zentsup(kobs,4) = REAL(IQC3,jprd)
          iterr(37)        = iterr(37) + 1
        ENDIF
      ENDIF
    ENDDO levels

    IF (l_refrac) THEN
      dndz(:)   = 0._jprd
      d2ndz2(:) = 0._jprd

      DO jw = iw0+1, kw-1   ! calcul dn/dz
        jw0 = jw - iw0
        IF (ANY(zwagon(jw:jw+1,7) == rabso) .AND. ANY(zwagon(jw:jw+1,3) == rabso)) THEN
          dndz(jw0)    = rabso
        ELSE
          dndz(jw0) = (zwagon(jw+1,7) - zwagon(jw,7)) / MAX(1.0E-3_jprd,(zwagon(jw+1,3) - zwagon(jw,3)) * 1.E-3)
          zwagon(jw,6) = dndz(jw0) * 1.E-3_jprd   ! dN/dz observation in m-1
        ENDIF
      ENDDO
      IF (kw-iw0 <= 1) THEN  ! si on a qu'un seul wagon
        dndz(1) = rabso
      ELSE
        dndz(kw-iw0) = dndz(kw-iw0-1)
        zwagon(kw,6) = zwagon(kw-1,6)
      ENDIF

!DEC$ NOVECTOR
      DO jw = iw0+1, kw-1   ! calcul d2n/dz2
        jw0 = jw - iw0
        IF (ANY(dndz(jw0:jw0+1) == rabso)) THEN
          d2ndz2(jw0) = rabso
        ELSE
          d2ndz2(jw0) = (dndz(jw0+1) - dndz(jw0)) / MAX(1.0E-3_jprd,(zwagon(jw+1,3) - zwagon(jw,3)) * 1.E-3)
        ENDIF
      ENDDO
      IF (kw-iw0 <= 1) THEN  ! si on a qu'un seul wagon
        d2ndz2(1) = rabso
      ELSE
        d2ndz2(kw-iw0) = d2ndz2(kw-iw0-1)
      ENDIF

! --- get qc2, and qc3
      lqc2(:) = .TRUE.
      lqc3(:) = .TRUE.
      DO jw0 = 1, kw-iw0
        lqc2(jw0) = lqc2(jw0) .AND. &
                  & (MINVAL(dndz(jw0:kw-iw0)) > -50._jprd) .AND. &
                  & (dndz(jw0) < -0.001_jprd) .AND. &
                  & (dndz(jw0) /= 0._jprd) .AND. (dndz(jw0) /= rabso)
        lqc3(jw0) = lqc3(jw0) .AND. &
                  & (MINVAL(d2ndz2(jw0:kw-iw0)) >= -100._jprd) .AND. &
                  & (MAXVAL(d2ndz2(jw0:kw-iw0)) <= 100._jprd)
      ENDDO

! --- Apply qc2 and qc3
      DO jw = iw0+1,kw
        IF (ll_applyqc2 .AND. (.NOT.lqc2(jw-iw0))) THEN
          IQC2          = INT(zentsup(jw,4),jpim)
          IQC2          = IBSET(IQC2,17)
          zentsup(jw,4) = REAL(IQC2,jprd)
          iterr(24)     = iterr(24) + 1
        ENDIF
        IF (ll_applyqc3 .AND. (.NOT.lqc3(jw-iw0))) THEN
          IQC3          = INT(zentsup(jw,4),jpim)
          IQC3          = IBSET(IQC3,18)
          zentsup(jw,4) = REAL(IQC3,jprd)
          iterr(25)     = iterr(25) + 1
        ENDIF
      ENDDO
    ENDIF

  ENDDO subset

  IF (lhook) CALL Dr_Hook('GPSRO',1,zhook_handle)

END SUBROUTINE Gpsro


!**************************************************************************************************
! Subroutine/Function | Ssmi
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 01/03/2007
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           01/07/2009 F. Guillaume (CNRM/GMAP/OBS) : obs selection changed
!           14/08/2009 F. Guillaume : remise en forme de la subroutine
!**************************************************************************************************
SUBROUTINE Ssmi(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0,sid_prov,inddate
  INTEGER(KIND=jpim)                :: ifov,iscl,num_sat, typ_surf
  INTEGER(KIND=jpib)                :: kw0
  REAL(KIND=jprd)                   :: vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('SSMI',0,zhook_handle)

  iobs0 = kobs

    DO j=0,ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        sid_prov = NINT(values(j*kel+tconfig%iindice(001007)))
        SELECT CASE (ts_ssmi(sid_prov)%t_satsid%ModSid)
        CASE (-1)
          num_sat = sid_prov
        CASE (-9)
          iterr(2) = iterr(2) + 1
          CYCLE
        CASE DEFAULT
          num_sat = ts_ssmi(sid_prov)%t_satsid%ModSid
          CALL PrintSelect(ts_ssmi(sid_prov)%t_satsid,sid_prov)
        END SELECT
        CALL PrintSelect(ts_ssmi(sid_prov)%t_select,sid_prov)
        CALL PrintSelect(ts_ssmi(sid_prov)%t_surf,sid_prov)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- recuperation du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(030193)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(030193)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! selection des observations en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,ts_ssmi(sid_prov)%t_select))) THEN
        CYCLE
      ENDIF

! --- recuperation et controle lat/lon
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. abs(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! recuperation et controle du type de surface
      IF (values(j*kel+tconfig%iindice(013202)) /= rabsi .AND. &
        & ts_ssmi(sid_prov)%t_surf%SurfList(NINT(values(j*kel+tconfig%iindice(013202))))) THEN
        typ_surf = NINT(values(j*kel+tconfig%iindice(013202)))
      ELSE
        iterr(10) = iterr(10) + 1
         CYCLE
      ENDIF

      kobs = kobs + 1

      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! identite satellite
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCISTD) = ksec1(5)                  ! numero d'amendement
      zent(kobs,NCIRLN) = ktdlst(1)                 ! type de codage bufr

      zentsup(kobs,1)   = 6                          ! type de capteur
      zentsup(kobs,2)   = iscl                      ! scan line
      zentsup(kobs,3)   = ifov                      ! fov
      zentsup(kobs,4)   = typ_surf                   ! type de surface
      zentsup(kobs,5)   = NINT(values(j*kel+tconfig%iindice(008003))) ! signification verticale

      kw0 = 0

      DO jc=0,tconfig%icheck(1) - 1
        IF (values(j*kel+tconfig%iindice(012063)+jc) /= rabsi .AND. &
          & SelChannels(jc+1,ts_ssmi(sid_prov)%t_select)) THEN
          kw0                = kw0 + 1
          zwagon((kw0+kw),1) = Varno%rawbt
          zwagon((kw0+kw),2) = jc + 1                                     ! numero de canal
          zwagon((kw0+kw),4) = values(j*kel+tconfig%iindice(012063)+jc)   ! temperatures de brillance
          zwagon((kw0+kw),5) = 2063
        ENDIF
      ENDDO

! il faut au moins un niveau correct pour valider l'observation
      IF (kw0 == 0) THEN
        kobs     = kobs - 1
        iterr(7) = iterr(7) + 1
      ELSE
        kw                = kw + kw0
        zent(kobs,NCINLV) = kw0
      ENDIF

    ENDDO

IF (lhook) CALL Dr_Hook('SSMI',1,zhook_handle)

END SUBROUTINE Ssmi

!**************************************************************************************************
! Subroutine/Function | Ersuwi
! Source Filename     | bator_decodbufr_mod.F90
! Author              | C. PAYAN (CNRM/GMAP/OBS)
! Creation Date       |
!--------------------------------------------------------------------------------------------------
! Description : ERS data from ESA (ersuwi bdm table) reading
!--------------------------------------------------------------------------------------------------
! History :
!           01/12/2008 C. PAYAN : Cleaning (.not.llmkcmarpl case removed, only 2 ambiguous winds
!                                 permitted)
!           01/07/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
!**************************************************************************************************
SUBROUTINE Ersuwi(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim),PARAMETER :: jpmxbeam=JPANT ,jpmxwind=2 ,jpmxinvwind=2
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(KIND=jpim) :: isatid ,nbwsol ,inc
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim) :: j ,jc ,jmxwind
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim) :: ilev, iflag, iobs0
  INTEGER(KIND=jpib) :: iw0
  REAL(KIND=jprd) :: vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb) :: zhook_handle
=======
  REAL(KIND=jprd) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('ERSUWI',0,zhook_handle)

  nbwsol = 0  ! valeur min de solutions vents par defaut
  iflag  = 15 ! flag qualite wagon (3 en 1) et (3 en 3)
  iobs0  = kobs


    DO j=0,ksup(6)-1

! controle lat/lon
      vlat = values(j*kel+25)
      vlon = values(j*kel+26)
      IF (ABS(vlat) > 90._jprd .OR. ABS(vlon) > 180._jprd) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! controle date
      IF (.NOT.(VerifDate(INT(values(j*kel+19:j*kel+24)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

      kobs = kobs + 1

      zent(kobs,NCIOTP) = NSCATT
      zent(kobs,NCIRFL) = 11111
      isatid            = NINT( MIN( MAX(0._jprd,values(j*kel+1)),REAL(NABSO,jprd) ) )        ! ident (ERS1,ERS2)=(/1,2/)
      zent(kobs,NCIOCH) = values(j*kel+3)*1000+ksec1(7) ! code producteur (ESA=210) + ODB codetype == ERSUWI BUFR subtype
      WRITE(clsid(kobs),'(5x,i3.3)') isatid
      zent(kobs,NCIDAT) = values(j*kel+19)*10000+values(j*kel+20)*100+values(j*kel+21)
      zent(kobs,NCIETM) = values(j*kel+22)*10000+values(j*kel+23)*100+values(j*kel+24)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIRLN) = ktdlst(1)       ! type de codage bufr
      zentsup(kobs,1)   = 150             ! sensor
      zentsup(kobs,2)   = values(j*kel+44)  ! ESA wind solution flag

!ERS bodies ,in short:
!(uamb,vamb)=(125,124) ,sigma0=122 ,(ddESA,ffESA)=(111,112), (uESA,vESA)=(41,42)
!   for LMKCMARPL part in IFS/AAA, we need exactly 2*(125,124),3*122,(111,112),(41,42)
!Respect the order for a good screening run and some complete prints
      iw0  = kw
      ilev = 0

      jmxwind = jpmxinvwind
      inc     = 2
      DO jc=0,jmxwind-1  ! on initialise les bodies u/v des vents ambigus
        kw           = kw + 1
        ilev         = ilev + 2
        zwagon(kw,1) = Varno%scatu
        kw           = kw + 1
        zwagon(kw,1) = Varno%scatv
      ENDDO

      inc = 5
      DO jc=0,jpmxbeam-1
        kw           = kw + 1
        ilev         = ilev + 1
        zwagon(kw,1) = Varno%scatss
        zwagon(kw,6) = values(j*kel+31+(jc*inc))   ! missing packet counter
        zwagon(kw,4) = values(j*kel+29+(jc*inc))   ! backscatter value (dB)
        zwagon(kw,5) = iflag
        zwagon(kw,7) = values(j*kel+28+(jc*inc))   ! angle azimuth (deg)
        zwagon(kw,8) = values(j*kel+27+(jc*inc))   ! angle incidence (deg)
        zwagon(kw,9) = values(j*kel+30+(jc*inc))   ! noise value
      ENDDO

!   inc=4
      DO jc=0,0          ! solution producteur (dd,ff) + (u,v)
        kw           = kw + 1
        ilev         = ilev + 2
        zwagon(kw,1) = Varno%dd
        zwagon(kw,4) = values(j*kel+43)     ! dd (deg) vent solution producteur
        kw           = kw + 1
        zwagon(kw,1) = Varno%ff
        zwagon(kw,4) = values(j*kel+42)     ! force (m/s) vent solution producteur
        kw           = kw + 1
        ilev         = ilev + 2
        zwagon(kw,1) = Varno%u10m                   ! body u solution producteur
        kw           = kw + 1
        zwagon(kw,1) = Varno%v10m                   ! body v solution producteur
      ENDDO

      IF( ilev == 0 ) THEN
        iterr(7) = iterr(7) + 1
        kobs     = kobs - 1
        kw       = iw0
      ELSE
        zent(kobs,NCINLV) = ilev
      ENDIF
    ENDDO

IF (lhook) CALL Dr_Hook('ERSUWI',1,zhook_handle)

END SUBROUTINE Ersuwi

!**************************************************************************************************
! Subroutine/Function | Ascat
! Source Filename     | bator_decodbufr_mod.F90
! Author              | C. PAYAN (CNRM/GMAP/OBS)
! Creation Date       |
!--------------------------------------------------------------------------------------------------
! Description :
!           forcing prod and llmkcmarpl:
!             - prod=Eumetsat (L1B Ascat) ---> llmkcmarpl=.T.
!             - prod=KNMI (L2B Ascat) and llmkcmarpl=.T. ---> prod=-prod
!           note: body term is ambiguous here, meaning generally one wind components couple
!--------------------------------------------------------------------------------------------------
! History :
!           01/07/2009 F. Guillaume (CNRM/GMAP/OBS) : remise en forme de la subroutine
! Modifications :
!           05/02/2012 C. Payan (CNRM/GMAP/OBS) : English comments, clean the use of llreorder (now
!             independent of llmkcmarpl)
!           21/02/2014 C. Payan (CNRM/GMAP/OBS) : ASCAT BUFR template completly configurable by 
!             param.cfg => prepare to Ascat BUFR template evolution +various minor cleanings
!             base 40_op1.02, targets 03 + 40_t1.05
!**************************************************************************************************
SUBROUTINE Ascat(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim),PARAMETER :: jpmxbeam=JPANT ,jpmxinvwind=2 ,jpmxwbodies=144
  REAL(KIND=jprd),PARAMETER    :: ppdpi=180._jprd

  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim) :: iflag_l1b ,nbwsolbufr ,nbwsol ,icellmx
  INTEGER(KIND=jpim) :: inc ,inbwbodies
  INTEGER(KIND=jpim) :: j ,jc ,jmxwind
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim) :: ilev, iflag, iobs0, inddate
  INTEGER(KIND=jpim) :: iprod, iprodsec, isatid, idate, icodmes, icell
  INTEGER(KIND=jpib) :: iw0
  INTEGER(KIND=jpim) ,DIMENSION(0:jpmxwbodies-1)   :: idxord

  REAL(KIND=jprd) :: vlat ,vlon ,zff ,zdd ,zu ,zv
  REAL(KIND=jprd)    ,DIMENSION(0:jpmxwbodies-1)   :: zddtab ,zwmletab
<<<<<<< HEAD
  REAL(KIND=jprb) :: zhook_handle
=======
  REAL(KIND=jprd) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  LOGICAL         :: llmkcmarpl, llreorder

  IF (lhook) CALL Dr_Hook('ASCAT',0,zhook_handle)

  iflag      = 15 ! flag qualite wagon (3 en 1) et (3 en 3)
  iobs0      = kobs
  llmkcmarpl = .FALSE. !updated in subset loop, function of codetype
  llreorder  = .FALSE. !updated in subset loop, function of codetype

  subset : DO j=0,ksup(6)-1

! some initializations before to read the subset
    nbwsol      = 0 ! min value of wind solutions by default, updated by NScaWSolMax_DcdAscat versus bufr
    inbwbodies  = 0 ! idem, init nb of wind bodies in bufr (couple of (dd,ff))
    idxord(:)   = (/(jc,jc=0,jpmxwbodies-1)/) !by default, idxord(jc)=jc

! lat/lon checking
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90._jprd .OR. ABS(vlon) > 180._jprd) THEN
      iterr(5) = iterr(5) + 1
      CYCLE subset
    ENDIF

! - date retrieval and checking
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE subset
    ENDIF

! cell xygrid size checking
    IF (values(j*kel+tconfig%iindice(005033)) /= ASCAT_XYGRID) THEN
      iterr(10) = iterr(10) + 1
      CYCLE subset
    ENDIF

! icell integer and 1<= icell <=icellmx(42|82) checking
    icell   = NABSO
    icellmx = 0
    IF (ASCAT_XYGRID == 25000._jprd) icellmx = JPACELL
    IF (ASCAT_XYGRID == 12500._jprd) icellmx = JPACELL_HR
    icell = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(006034))),REAL(NABSO,jprd) ) )
    IF (icell == nabso .OR. icell < 1 .OR. icell > icellmx ) THEN
      IF (icellmx == 0) THEN
        iterr(11) = iterr(11) + 1
      ELSE
        iterr(12) = iterr(12) + 1
      ENDIF
      CYCLE subset
    ENDIF

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSCATT
    zent(kobs,NCIRFL) = 11111

    iprod    = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001033))),REAL(NABSO,jprd) ) )  ! producers (Eumetsat|KNMI)=(254|99)
    iprodsec = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001034))),REAL(NABSO,jprd) ) )  ! sub-centre code producer
    isatid   = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(001007))),REAL(NABSO,jprd) ) )  ! ident (ERS|METOP-2(A)|METOP-B)=(2|4|3)
    WRITE(clsid(kobs),'(5x,i3.3)') isatid
    IF (isatid == 2) THEN
      icodmes    = NSCAT2                !ERS
      llmkcmarpl = LMKCMARPL(NSCAT2SQ,NSCATTSQ)
      llreorder  = LSCAT_REORDER(NSCAT2SQ) !tune the call to SortScatIdx
    ELSE
      icodmes    = NSCAT3                !ASCAT on Metop
      llmkcmarpl = LMKCMARPL(NSCAT3SQ,NSCATTSQ)
      llreorder  = LSCAT_REORDER(NSCAT3SQ) !tune the call to SortScatIdx
    ENDIF
    IF (iprod == 254) llmkcmarpl = .TRUE.   !producer Eumetsat (wind inversion to do in screening)
    IF (llmkcmarpl .AND. iprod == 99) iprod = 255 !set to missing value (according to WMO306_vI2_CommonTable_en.pdf)
      !iprod/=99 => OSI-SAF L2B wind product will be ignored, replaced by wind inverted in screening
    zent(kobs,NCIOCH) = iprodsec*1000000+iprod*1000+icodmes  !ASCAT on Metop
    idate = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIDAT) = idate
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIRLN) = ktdlst(1)       ! bufr type code
    zentsup(kobs,1)   = 190             ! sensor
    zentsup(kobs,3)   = icell           ! cell number

    IF (.NOT.llmkcmarpl) THEN         ! OSI-SAF L2B wind product part
      zentsup(kobs,2) = values(j*kel+tconfig%iindice(021155))                         ! cell quality flag
      nbwsolbufr      = NINT( MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(021101))),REAL(NABSO,jprd) ) )
      nbwsol          = MAX(nbwsol,MIN(NScaWSolMax_DcdAscat,nbwsolbufr))   ! nb of amb vectors we keep
      zentsup(kobs,5) = nbwsol
      inbwbodies = MAX(inbwbodies, &
       & MIN( jpmxwbodies,NINT(MIN( MAX(0._jprd,values(j*kel+tconfig%iindice(031001))), &
       & REAL(NABSO,jprd))) )) ! nb of wind bodies in bufr (between 1 and 144 !)
!Home-made flag for scaqc (iniersca + ascatif adaptation, in kflag in ascatif)
!                           BIT I+1*JPANT: LAND FRACTION EXCEEDED
      inc     = tconfig%ioffset(1)
      iflag_l1b = 0_jpim                    ! init flag of "home-made" prodflag
      XLFRMAX = 0._jprd
      prodflag : DO jc=0,jpmxbeam-1
        IF (values(j*kel+tconfig%iindice(021166)+(jc*inc)) > XLFRMAX) iflag_l1b = IBSET(iflag_l1b,jc)
      ENDDO prodflag
      zentsup(kobs,4) = iflag_l1b           ! prodflag
    ENDIF

!ASCAT bodies, in short:
!(uamb,vamb)=(125,124) ,sigma0=122 ,normalized soil_moisture=179 ,soil_moisture=180
!   if(llmkcmarpl), we need exactly 2*(125,124),3*122,1*179,1*180
!   else 2*(125,124) for assimilation ,3*122 for QC ,to define 179 ,180 (if we use soil_moisture)
    iw0  = kw
    ilev = 0

    IF ((nbwsol >= 1 .AND. inbwbodies >= nbwsol) .OR. llmkcmarpl) THEN
!there is wind data to process
      IF (llmkcmarpl) THEN
        jmxwind = jpmxinvwind
      ELSE
        jmxwind = nbwsol        !jmxwind <= nbwsolbufr
      ENDIF
      IF (jmxwind > jpmxwbodies) CALL Abor1('** ERROR Ascat : number wind solutions > number supported')
      inc = tconfig%ioffset(2)
      IF (inbwbodies > 2 .AND. llreorder .AND. .NOT.llmkcmarpl) THEN
!if nb wind bodies>2 in bufr, bodies are reordered, the first is the most likely then the opposite, then the rest (if jmxwind>2)
        zddtab(:)   = rabsi
        zwmletab(:) = rabsi
        zddtab(0:inbwbodies-1)   = values((/(j*kel+jc,jc=tconfig%iindice(011011),tconfig%iindice(011011)+(inbwbodies-1)*inc,inc)/))
        zwmletab(0:inbwbodies-1) = ABS(values((/(j*kel+jc,jc=tconfig%iindice(021156), &
         & tconfig%iindice(021156)+(inbwbodies-1)*inc,inc)/)))
        CALL SortScatIdx(nbwsolbufr,zddtab(0:inbwbodies-1),zwmletab(0:inbwbodies-1),rabsi,idxord(0:jmxwind-1))
        idxord(0:jmxwind-1)=idxord(0:jmxwind-1)-1 !because in BUFR's world, idx begins at 0
      ENDIF
      wagons_ambwinds : DO jc=0,jmxwind-1 ! initialization of wind bodies
        zu = rabsi
        zv = rabsi           ! remains to RABSI if llmkcmarpl ;(dd,ff) processing in screening
        IF (.NOT.llmkcmarpl) THEN     ! OSI-SAF L2B wind product retrieval
          zff = values(j*kel+tconfig%iindice(011012)+(idxord(jc)*inc))
          IF (zff < 0._jprd .OR. zff > 50._jprd) CYCLE wagons_ambwinds
          zdd = values(j*kel+tconfig%iindice(011011)+(idxord(jc)*inc))     ! dd in deg
          IF (zdd < 0._jprd .OR. zdd > 360._jprd) CYCLE wagons_ambwinds
          CALL uvcom(zdd,zff,zu,zv)
        ENDIF
        kw   = kw + 1
        ilev = ilev + 2
        zwagon(kw,1) = Varno%scatu
        IF (zu /= rabsi) THEN
          zwagon(kw,2) = values(j*kel+tconfig%iindice(021156)+(idxord(jc)*inc)) ! mle residual - invresid
          zwagon(kw,3) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc)) ! likelihood producteur
        ENDIF
        zwagon(kw,4) = zu                          ! zonal wind
        IF (zu /= rabsi) zwagon(kw,5) = iflag
        kw = kw + 1
        zwagon(kw,1) = Varno%scatv
        IF (zv /= rabsi) THEN
          zwagon(kw,2) = values(j*kel+tconfig%iindice(021156)+(idxord(jc)*inc)) ! mle residual - invresid
          zwagon(kw,3) = values(j*kel+tconfig%iindice(021104)+(idxord(jc)*inc)) ! likelihood producteur
        ENDIF
        zwagon(kw,4) = zv                          ! meridional wind
        IF (zv /= rabsi) zwagon(kw,5) = iflag
      ENDDO wagons_ambwinds
    ENDIF

    IF (llmkcmarpl) THEN
      inc = tconfig%ioffset(1)
      wagons_sigma0s : DO jc=0,jpmxbeam-1
        kw   = kw + 1
        ilev = ilev + 1
        zwagon(kw,1)  = Varno%scatss
        zwagon(kw,4)  = values(j*kel+tconfig%iindice(021062)+(jc*inc))  ! backscatter value (dB)
        zwagon(kw,5)  = iflag
        zwagon(kw,7)  = values(j*kel+tconfig%iindice(002134)+(jc*inc))  ! angle azimuth (deg)
        zwagon(kw,8)  = values(j*kel+tconfig%iindice(002111)+(jc*inc))  ! angle incidence (deg)
        zwagon(kw,9)  = values(j*kel+tconfig%iindice(021063)+(jc*inc))  ! Kp noise value (%)
        zwagon(kw,10) = values(j*kel+tconfig%iindice(021158)+(jc*inc))  ! Kp estimate quality flag
        zwagon(kw,11) = values(j*kel+tconfig%iindice(021159)+(jc*inc))  ! sigma0 usability flag
        zwagon(kw,12) = values(j*kel+tconfig%iindice(021166)+(jc*inc))  ! land fraction 
      ENDDO wagons_sigma0s
    ENDIF

!wagons normalized soil moisture + soil moisture
    IF (llmkcmarpl .OR. values(j*kel+tconfig%iindice(040001)) /= rabsi) THEN
      kw   = kw + 1
      ilev = ilev + 1
      zwagon(kw,1)  = Varno%nsoilm
      zwagon(kw,4)  = values(j*kel+tconfig%iindice(040001))             ! normalized soil moisture (%)
      zwagon(kw,5)  = iflag
      zwagon(kw,13) = values(j*kel+tconfig%iindice(040002))             ! soilmoisture std
      zwagon(kw,14) = values(j*kel+tconfig%iindice(040005))             ! sm correction flag
      zwagon(kw,15) = values(j*kel+tconfig%iindice(040006))             ! sm processing flag
      zwagon(kw,16) = values(j*kel+tconfig%iindice(040009))             ! wetland fraction flag
      zwagon(kw,17) = values(j*kel+tconfig%iindice(040010))             ! topographic complexity flag
      kw   = kw + 1
      ilev = ilev + 1
      zwagon(kw,1)  = Varno%soilm                          ! body for soil moisture
      !COMMENT zwagon(kw,4)  = rabsi               ! soil moisture (%), computed out of Bator
      ! following values duplication from normalized soil moisture (as bufr2odb_ascat)
      zwagon(kw,5)  = iflag
      fill_sm: DO jc=12,16
        zwagon(kw,jc) = zwagon(kw-1,jc)
      ENDDO fill_sm
    ENDIF
!end wagon

    IF (ilev == 0) THEN
      iterr(7) = iterr(7) + 1
      zent(kobs,:)    = rabsi
      zentsup(kobs,:) = rabsi
      kobs = kobs - 1
      kw   = iw0
    ELSE
      zent(kobs,NCINLV) = ilev
    ENDIF
  ENDDO subset

IF (lhook) CALL Dr_Hook('ASCAT',1,zhook_handle)

END SUBROUTINE Ascat

!**************************************************************************************************
! Subroutine/Function | bator_lbufr_radar (Radarv)
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. GUILLAUME (CNRM/GMAP/OBS)
! Creation Date       | 01/09/2006
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           01/02/2007 T. MONTMERLE (CNRM/GMAP/OBS)
!           01/05/2007 D. PUECH (CNRM/GMAP/OBS) : reecriture a la norme Bator
!           01/07/2007 F. GUILLAUME : correctif
!           01/10/2007 F. GUILLAUME : prise en compte des nouvelles tables BUFR de la DSO
!           01/02/2008 C. FACCANI : ajout de l'azimuth dans ztwag
!           01/06/2008 F. GUILLAUME : prise en compte du nouveau format BUFR (subset)
!           20/08/2009 F. GUILLAUME : preparation a la remise en forme de la subroutine
!           25/05/2010 E. WATTRELOT : correctif sensibilite des radars
!           18/06/2010 F. Guillaume : call to ABOR1() instead using STOP
!           18/01/2011 R. EL KHATIB : Radar sampling controlled by namelist
!                                     proper label "bator_lbufr_radar" for DrHook
!           05/07/2011 F. Guillaume : bugfix concernant les vents Doppler
!           01/03/2012 E. Wattrelot : reading of the signal attenuation
!           27/03/2012 T. MONTMERLE and C. GEIJO (AEMET): Cleaning and handling of polar data
!           29/05/2012 F. Guillaume : support for grids containing up to 262144 observations (512x512).
!           14/11/2018 M. Martet    : modification of attenuation correction
!**************************************************************************************************
SUBROUTINE  bator_lbufr_radar(nomfic,kobs,kw,kfic,TabSlots)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(KIND=jpim), INTENT(IN)    :: kfic
  CHARACTER(LEN=*),  INTENT(IN)    :: nomfic
  INTEGER(KIND=jpim)                :: kel
  INTEGER(KIND=jpim)                :: iret, iword, i, j, nb_obs, nb_elev, nulbufr
  INTEGER(KIND=jpim)                :: i_elev,ifreq, i0, i1, ilw, kobs0, iligne, icol, irow
  INTEGER(KIND=jpib)                :: kw0, nbw, iw
  INTEGER(KIND=jpim)                :: i_indic, il_date, il_heure, il_heure_elev
  INTEGER(KIND=jpim)                :: ioffset1,ioffset2,ioffset3
  INTEGER(KIND=jpim)                :: iobs, ioff, ispindir
  INTEGER(KIND=jpim)                :: nx, ny, no_col, no_raw, jlev, jpac, inlv, nblev
  INTEGER(KIND=jpim)                :: ivf, iflag, iretalloc, iflagatt, ipolar, iWMOblock
  LOGICAL                           :: empty    ! .FALSE. = doppler radar --> wind available
  REAL(KIND=jpib)                   :: zdimhpix, zdimhpiy, zhsta, zhant, zsensib, zconst
  REAL(KIND=jprd)                   :: vlat0, vlon0, vt ,vf, zlat, zlon, rae, zdoppler
  REAL(KIND=jprd)                   :: zdistX, zdistY, zalpha, zalt, zminu, zseco, zelev
  REAL(KIND=jprd)                   :: zthreshold, zatt, zdso, zatt2way, zaznorth
  REAL(KIND=jprd)                   :: zdownb, zdowres, zdowmin, zdx, zdy, zphi
<<<<<<< HEAD
  REAL(KIND=jprd), DIMENSION(:,:),ALLOCATABLE :: ztent, ztwag
  REAL(KIND=jprd), DIMENSION(:),  ALLOCATABLE :: zazim, xelev, zdist
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
  REAL(KIND=jprd), DIMENSION(:,:),ALLOCATABLE :: ztent, ztwag
  REAL(KIND=jprd), DIMENSION(:),  ALLOCATABLE :: zazim, xelev, zdist
>>>>>>> mf-CY46T1_bf.02
  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: zthmask
!-----------------------------------------------------------------------------------------

IF (lhook) CALL Dr_Hook('bator_lbufr_radar',0,zhook_handle)

WRITE(batout,*) "====>> BATOR_LBUFR_RADAR"

i_elev = 0             ! Elevation counter
rae    = RA*4./3.      ! Effective radius of the Earth
iret=0
zdso=0.                ! offset in range
zaznorth=0.            ! azimut offset
zatt2way=0.            ! Attenuation in dBZ/Km
zthreshold=0.          ! detection threshold

CALL pbopen(nulbufr,TRIM(nomfic),'r',iret)
IF (iret /= 0) CALL Abor1('** ERROR Radar : cannot open bufr file')

nb_elev = TREF_FICOBS(kfic)%nbsubset
nb_obs  = 0
ilw     = TREF_FICOBS(kfic)%ilwag

! Read in bufr file
!-----------------
100  CONTINUE
  CALL pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  IF (iret == -1) go to 200
  IF(iret < -1) CALL Abor1('** ERROR Radar : can''t read bufr file')

  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  IF (iret /= 0) CALL Abor1('** ERROR Radar : can''t expand bufr sections 0 to 2')
  IF (ksup(6) /= 512 .AND. ksup(6) /= 450 .AND. ksup(6) /= 1) THEN
     WRITE(batout,*) '** ERROR Radar: WRONG NUMBER OF SUBSET',ksup(6)
     go to 100
  ENDIF

  kel=jwork/ksup(6)
  IF (kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  IF (iret /= 0) then
     WRITE(batout,*) '** ERROR Radar in BUFREX iret ',iret
     go to 100
  ENDIF

  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  IF (ktdlst(6) .ne. 002205) then  ! Coding type
     WRITE(batout,*) '** ERROR Radar: INCORRECT ktdlst(6): expected 002205 but found ',ktdlst(6)
     go to 100
  ENDIF

! Offset computations depending of the sequence version
  ioffset1 = 60 + nint(values(60)) * 3
  IF (ksec1(8) >= 12) THEN
    ioffset2 = ioffset1 + 24 + nint(values(ioffset1+24)) * 1
    ioffset3 = ioffset2 + 13 + nint(values(ioffset2+13)) * 1
  ELSE
    ioffset2 = ioffset1 + 26 + nint(values(ioffset1+26)) * 1
    ioffset3 = ioffset2 + 10 + nint(values(ioffset2+10)) * 3
  ENDIF

! Reading and check of global variables
!--------------------------------------
  IF (ksec1(8) >= 12) THEN
    zdoppler = values(ioffset1+23)
    zminu    = values(ioffset2+11)
    zseco    = values(ioffset2+12)
    zelev    = values(ioffset2+10)
  ELSE
    zdoppler = values(ioffset1+24)
    zminu    = values(ioffset2+12)
    zseco    = values(ioffset2+13)
    zelev    = values(ioffset2+11)
  ENDIF

! reject elevation larger than 80 deg or negative
  IF (zelev > 80. .or. zelev < 0.) THEN
     WRITE(batout,*) ' WRONG ELEVATION:',zelev
     goto 100
  ENDIF

! Check elevation time
  IF (zminu == RABSI .OR. zseco == RABSI) THEN
     WRITE(batout,*) 'Elevation time INCORRECT'
     go to 100
  ENDIF

! Check for multiple defined elevations
  DO i = 1, i_elev
     IF ( zelev == xelev(i) ) THEN
        WRITE(batout,*) '*** ELEVATION ',xelev(i),' already processed. Go to the next one'
        goto 100
     ENDIF
  ENDDO

! Reading of the radar geometry
!-------------------------------
  IF (i_elev == 0) THEN

! Check the radar type
    i_indic=floor(values(10))*1000+floor(values(11))! WMO id
    iWMOblock=floor(values(10))
    WRITE(batout,*) '++++++++++++++++++++++++++++++++++++++++'
    select case (nint(zdoppler))
    case(1)
      WRITE(batout,*) '====>>   ',i_indic,' :     DOPPLER RADAR'
    case(0)
      WRITE(batout,*) '====>>   ',i_indic,' :     NOT A DOPPLER RADAR'
    case default
      WRITE(batout,*) ' RADAR TYPE ', nint(zdoppler), ' UNKNOWN. SKIPPING ELEV.'
      goto 100
    end select

! Specific initialization for AEMET's radars
    IF (iWMOblock == 8) THEN
       zdso=130.
       zatt2way=0.016
    ENDIF

! Grid
    zdimhpix = values(ioffset1+1)
    zdimhpiy = values(ioffset1+2)
    zhsta = values(18)
    zhant = values(19)
    nx = floor(values(ioffset1+3))
    ny = floor(values(ioffset1+4))

    ipolar =floor(values(3))  ! Coordinate Grid
    select case (ipolar)
    case(0)
       WRITE(batout,*) '                USING CARTESIAN GRID'
       WRITE(batout,*) ' '
       WRITE(BATOUT,*) 'Resolution :',zdimhpix,' m x',zdimhpiy,' m'
    case(1)
       WRITE(batout,*) '                USING POLAR GRID'
       WRITE(batout,*) ' '
       zdimhpiy = zdimhpiy/1000.         ! Resolution in azimuth (deg)
       WRITE(BATOUT,*) 'Resolution :',zdimhpix,' m x',zdimhpiy,' deg'
       IF ( abs (zdimhpiy*ny - 360.) > zdimhpiy ) then
          WRITE(batout,*) "! Missing azimuth !"
          goto 100
       ENDIF
       ispindir=1       ! Scanning direction: clockwise
       IF ( values(30) == 2 ) ispindir=-1   ! counter-clockwise
    case default
       WRITE(batout,*) ' USING UNKNOWN GRID -> SKIPPING ELEV'
       goto 100
    end select
    WRITE(BATOUT,*) 'Nb of pixels :',nx,'x',ny

! Checks/Allocations
!--------------------
    nb_obs = nx * ny
    nbw = 3 * nb_elev * nb_obs
    WRITE(batout,*) "nb_obs:",nb_obs," nb_elev:",nb_elev," ilw:",ilw," nbw:",nbw

    IF (.NOT.ALLOCATED(ztent)) THEN
      allocate (ztent(nb_obs,NCILET),ztwag(nbw,ilw),xelev(nb_elev),zdist(nb_obs),zazim(nb_obs),STAT=iretalloc)
      IF (iretalloc /= 0) CALL Abor1('** ERROR Radar : cannot allocate memory for ztent(:,:),ztwag(:,:),xelev(:),zdist(:),zazim(:)')
      ztent(:,:)=RABSO ; ztent(:,NCINLV)=0
      ztwag(:,:)=RABSO ; xelev(:) = RABSO
      zazim(:)=RABSO
    ENDIF

! Location
    vlat0 = values(12)
    vlon0 = values(13)
    IF ((abs(vlat0) > 90.).or.(abs(vlon0) > 180.)) THEN
      WRITE(batout,*) "! Radar lost in the paralell universe !"
      nb_obs = 0
      go to 100
    ENDIF

! Sensibility
    zsensib = values(40)
    zconst  = values(57)
    write(BATOUT,*)'Minimum detectable signal at 1 km:',zsensib
    write(BATOUT,*)'Radar constant:',zconst

! DOW parameters
    zdowmin = values(ioffset2+2)
    zdownb  = values(ioffset2+3)
    zdowres = values(ioffset2+5)
    write(BATOUT,*) zdownb,' DOWs coded from ',zdowmin,' every ',zdowres,' m/s'

! Date
    IF (.NOT.(VerifDate(int(values(4:9)),TabSlots))) THEN
      WRITE(batout,*) "! Pb with observation times !"
      nb_obs = 0
      goto 100
    ENDIF

    il_date  = int(values(4))*10000+int(values(5))*100+int(values(6))
    il_heure = int(values(7))*10000+int(values(8))*100+int(values(9))

! Storrage in ODB arrays
    JPXRADS = JPXRADS + 1
    TREF_RADAR(JPXRADS)%ident = i_indic
    WRITE(TREF_RADAR(JPXRADS)%type,'(3x,i5.5)') nint(zdoppler)
    TREF_RADAR(JPXRADS)%lat       = vlat0
    TREF_RADAR(JPXRADS)%lon       = vlon0
    TREF_RADAR(JPXRADS)%stalt     = zhsta
    TREF_RADAR(JPXRADS)%antenht   = zhant
    TREF_RADAR(JPXRADS)%beamwidth = values(23)
    TREF_RADAR(JPXRADS)%frequency = values(32)

  ELSE
    IF ( zdimhpix /= floor(values(ioffset1+1)) .OR. &
    &    (ipolar == 0 .AND. zdimhpiy /= values(ioffset1+2)) .OR. &
    &    (ipolar == 1 .AND. zdimhpiy /= values(ioffset1+2)/1000.)) THEN
       WRITE(batout,*) "! Mixed ranges/azimuth in the same BUFR file !"
       goto 100
     ENDIF

     IF ( floor(values(18)) /= zhsta .OR. floor(values(19)) /= zhant .OR. &
    &    floor(values(ioffset1+3)) /= nx .OR. floor(values(ioffset1+4)) /= ny .OR. &
    &    abs (values(12)-vlat0) > epsilon(vlat0) .OR.  &
    &    abs(values(13)-vlon0) > epsilon(vlon0) ) THEN
        WRITE(batout,*) "! Inconsistent elevations in the same BUFR file !"
        goto 100
     ENDIF

     IF ((ispindir==1 .AND. values(30)/= 1).OR.(ispindir==-1 .AND. values(30)/=2)) THEN
        WRITE(batout,*) "! Inconsistent scanning directions in the same BUFR file !"
        goto 100
     ENDIF
  ENDIF ! i_elev=0

! The elevation seems OK
  i_elev=i_elev+1
  xelev(i_elev)=zelev
  il_heure_elev = int(values(7))*10000+int(zminu)*100+int(zseco)

  WRITE(batout,*) '  '
  WRITE(batout,*) '**** ELEVATION :  ', zelev,'****'

! Reading and storrage of the data
!----------------------------------
  iobs=0 ; iw=0
  ioff=ioffset3+2

  iligne = int(values(ioffset3+1))    ! nb of rows/ of azimuth for 1 subset BUFR
  IF (ksup(6) > 1) iligne= ksup(6)    ! nb of rows/ of azimuth

  DO jpac=1,iligne
     nblev=int(values(ioffset3+2))    ! nb of columns/ of ranges

  DO jlev=1,nblev
    iobs=iobs+1 ; inlv=0

! Computing of the geometry using the first elevation only
    IF (i_elev == 1) THEN

      IF (ipolar == 0) THEN      ! Cartesian case

         no_col = modulo((iobs-1),nx)+1
         no_raw = ((iobs-1) - no_col + 1)/nx+1
         zdistX = zdimhpix * (no_col + 0.5 - (0.5 * nx))                    ! distance along X (m)
         zdistY = zdimhpiy * (no_raw + 0.5 - (0.5 * ny))                    ! distance along Y (m)
         zdist(iobs) = zdistX**2 + zdistY**2
         zalt = RA + sin(zelev*RADIANS) * sqrt(zdist(iobs)) + zdist(iobs)/2./rae

         if ( ABS((RA**2 + zalt**2 - zdist(iobs)) / (2. * RA * zalt)) <= 1.) THEN
               zalpha = acos((RA**2 + zalt**2 - zdist(iobs)) / (2. * RA * zalt))
         else
            nb_obs = 0
            go to 200
         endif

         zlat = 180./RPI * asin( sin(vlat0*RADIANS) * cos(zalpha) - &
     &     cos(vlat0*RADIANS) * sin(zalpha) * zdistY / sqrt(zdist(iobs)) )
         zlon = vlon0  + 180./RPI * asin( sin(zalpha)* &
     &     zdistX / sqrt(zdist(iobs)) /cos(zlat*RADIANS) )

         IF((zlat-vlat0) >= 0.) zazim(iobs)=ASIN(zdistX/sqrt(zdist(iobs)))
         IF((zlat-vlat0) < 0.)  zazim(iobs)=RPI-ASIN(zdistX/sqrt(zdist(iobs)))
         IF(zazim(iobs)  < 0.) zazim(iobs)=zazim(iobs)+2.*RPI
         IF(zazim(iobs)  >= 2.*RPI ) zazim(iobs)=zazim(iobs)-2.*RPI
         zazim(iobs) = zazim(iobs)*180./RPI ! azimuth in deg

      ELSE                      ! Polar case

         zdist(iobs) = (zdimhpix * (jlev - 0.5) + zdso)**2  ! (m2)
         zazim(iobs) = ispindir * zdimhpiy * ( jpac - 0.5) + zaznorth ! degrees
         zalt = RA + sin(zelev*RADIANS) * sqrt(zdist(iobs)) + zdist(iobs)/2./rae

         if ( ABS((RA**2 + zalt**2 - zdist(iobs)) / (2. * RA * zalt)) <= 1.) THEN
               zalpha = acos((RA**2 + zalt**2 - zdist(iobs)) / (2. * RA * zalt))
         else
            nb_obs = 0
            go to 200
         endif

         zlat = 180./RPI * asin( sin(vlat0*RADIANS) * cos(zalpha) + &
     &     cos(vlat0*RADIANS) * sin(zalpha) * cos(zazim(iobs)*RADIANS) )
         zlon = vlon0  + 180./RPI * asin( sin(zalpha)* &
     &     sin(zazim(iobs)*RADIANS) /cos(zlat*RADIANS) )

      ENDIF

      ztent(iobs,NCILAT)= zlat          ! Pixel latitude
      ztent(iobs,NCILON)= zlon          ! Pixel longitude
      ztent(iobs,NCIOTP)= NRADAR            ! ODB obstype
      ztent(iobs,NCIRFL)= 11111         ! Flag
      ztent(iobs,NCIOCH)= NRADA1             ! ODB codetype
      ztent(iobs,NCIALT)= zhsta    ! Station height
      ztent(iobs,NCIDAT)= il_date       ! Observation date
      ztent(iobs,NCIETM)= il_heure      ! Observation hour
      ztent(iobs,NCIRLN)= ktdlst(1)     ! Bufr coding type

      i0=3 * (nb_elev * (iobs-1)) + 1
      i1=3 * nb_elev * iobs
      ztwag(i0:i1,5) = zazim(iobs)          ! azimuth in deg
      ztwag(i0:i1,9) = sqrt(zdist(iobs))    ! distance horizontale du point
      ztwag(i0:i1,10)= values(21)           ! polarisation
      ztwag(i0:i1,11)= values(ioffset1+21)  ! anaprop

    ELSE ! For other elevations, only the altitude changes

      zalt = RA + sqrt(zdist(iobs)) * zelev * RADIANS + zdist(iobs)/2./rae

    ENDIF  ! ielev=1

! reflectivity and relative humidity
!-----------------------------------
    vt=values(ioff+1+(jlev-1)*3)  ! Z
    vf=values(ioff+2+(jlev-1)*3)  ! Quality flag coded on 1 byte

    IF (vf < 256.) THEN
       ivf = nint(vf)
       iflag = ibits(ivf,0,4)
       iflagatt = ibits(ivf,4,4)
       vf = real(iflag,KIND(vf))
       zatt = real(iflagatt,KIND(vf))
       !IF (i_indic == 7572) THEN
          IF ((zatt <= 6.) .AND.(zatt > 0.))  zatt = zatt - 0.5
          IF ((zatt <= 10.).AND.(zatt > 6.))  zatt = zatt + 1. + (zatt-7)
          IF ((zatt <= 14.).AND.(zatt > 10.)) zatt = zatt + 5.5 + 2*(zatt - 11)
          IF (zatt >14.) zatt=27
       !ENDIF

! Detection threshold
       zthreshold = zsensib - zconst + 40 +20.0*log10(sqrt(zdist(iobs))/100000.)
       IF (iWMOblock == 8) &   ! AEMET case
         & zthreshold = zsensib+20.0*log10(sqrt(zdist(iobs))/1000.) &
         &  + zatt2way*sqrt(zdist(iobs))/1000.
    ENDIF

    iw=3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1

    ztwag(iw,1) = Varno%refl              ! varno
    ztwag(iw,2) = zelev
    ztwag(iw,3) = zalt - RA + zhsta + zhant
    ztwag(iw,8) = vf
    ztwag(iw,12)= il_heure_elev
    IF ((((sqrt(zdist(iobs))<160000.)).AND.(vt <= 100.)).AND. &
         & ((vf>6.).OR.((vf<1.).AND.(zthreshold<=0.)))) THEN
       inlv=inlv+1
! Z
       ztwag(iw,4) = vt - 10.5 + zatt
       IF ((vf<1.).AND.(zthreshold<=0.)) ztwag(iw,4) = zthreshold + zatt

! RH if Z valid
       iw=3 * ((i_elev-1) + nb_elev * (iobs-1)) + 2
       ztwag(iw,1) = Varno%rh            ! varno
       ztwag(iw,2) = zelev
       ztwag(iw,3) = zalt - RA + zhsta + zhant
       ztwag(iw,4) = 0.
       ztwag(iw,8) = vf
       ztwag(iw,12)= il_heure_elev

       inlv=inlv+1
    ENDIF

! Doppler Velocity
!------------------
    vt=values(ioff+3+(jlev-1)*3)   ! DOW
    iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 3
    IF (nint(zdoppler) == 1 .AND. ((vf<1) .OR. (vf>6)) .AND. (sqrt(zdist(iobs))<150000.)) THEN
       IF (vt >= 0. .AND. vt <= zdownb) THEN
          ztwag(iw,4) = vt * zdowres + zdowmin + zdowres/2.
          inlv = inlv + 1
       ENDIF
    ENDIF
    ztwag(iw,8) = vf
    ztwag(iw,1) = Varno%dopp                                  ! varno
    ztwag(iw,2) = zelev
    ztwag(iw,3) = zalt - RA + zhsta + zhant
    ztwag(iw,12)= il_heure_elev
    ztent(iobs,NCINLV)=ztent(iobs,NCINLV)+inlv   ! Next profile

  ENDDO  ! Columns/range

  IF (ksup(6) >1 ) THEN
    ioff=jpac*kel+ioffset3+2
  ELSE
    ioff=ioff+nblev*3+1
  ENDIF

 ENDDO  ! Rows/Azimuth

!* Spatial Filtering of DOW
!---------------------------

  IF (nint(zdoppler) == 1 ) THEN
    call bator_radar_wind_cleaner('DOPW',ztent,ztwag,nbw,ilw,i_elev,nb_elev,ny,nx,.TRUE.,empty)
    IF (.not.empty) THEN
      call bator_filter_radar('DOPW',ztent,ztwag,nbw,ilw,i_elev,nb_elev,ny,nx)
      call bator_radar_wind_cleaner('DOPW',ztent,ztwag,nbw,ilw,i_elev,nb_elev,ny,nx,.FALSE.,empty)
    ELSE
      WRITE(batout,*) 'Wind data not avalaible. ELEVATION REJECTED'
    ENDIF
  ENDIF

!* Sub-sampling of every radar data
!-----------------------------------
  ifreq = nint(zsampl_radar/zdimhpix)
  WRITE(batout,*) "Thinning every ",zsampl_radar," km (each ",ifreq," pixels"

  IF (ipolar == 0) THEN   ! Cartesian case
     DO i=1,nx
        DO j=1,ny
          iobs=i + (j-1)*nx
          IF ((mod(j,ifreq) /= 0).or.(mod(i,ifreq) /= 0)) ztent(iobs,NCINLV) = 0
        ENDDO
     ENDDO
  ELSE                    ! Polar case
     IF ( .not. allocated(zthmask) ) THEN
        ALLOCATE (zthmask(nx,ny),STAT=iretalloc)
     ENDIF
     zthmask=.FALSE.
     DO i=1,2*nx
        DO j=1,2*nx
           IF ( mod(j,ifreq) /= 0 .or. mod(i,ifreq) /= 0 ) cycle
           zdx=i-(nx+0.5)
           zdy=j-(nx+0.5)
           icol = nint( sqrt( zdx**2 + zdy**2 ) + 0.5 )
           IF ( icol > nx ) CYCLE
           zphi = atan2(zdy,zdx) - RPI/2.
           IF ( zphi < 0. ) zphi = zphi + 2.*RPI
           irow = nint (0.5 + ny * zphi/(2.*RPI) )
           IF ( irow > ny ) CYCLE
           zthmask(icol,irow)=.TRUE.
        ENDDO
     ENDDO
     WRITE(batout,*) "Number of obs left after sub-sampling ",count(zthmask)
     DO irow=1,ny
        DO icol=1,nx
           iobs=icol + (irow-1)*nx
           IF ( .not. zthmask(icol,irow) ) ztent(iobs,NCINLV) = 0
        ENDDO
     ENDDO

  ENDIF

go to 100  ! Next elevation
200 continue

!* Compactage
!-------------
kobs0 = kobs; kw0=kw
DO i= 1, nb_obs
   IF ( ztent(i,NCINLV) > 0) THEN
     kobs=kobs+1
     zent(kobs,:) = ztent(i,:)
     WRITE(clsid(kobs),'(3x,i5.5)') i_indic ! idicatif WMO

     inlv = 0
     DO j=1,nb_elev*3
       iw = (j-1)+3*(nb_elev*(i-1))+1
       IF ( ztwag(iw,4) /= RABSO ) THEN
         kw=kw+1
         zwagon(kw,:) = ztwag(iw,:)
         inlv = inlv+1
       ENDIF
     ENDDO
     IF (ztent(i,NCINLV) /= inlv) &
     &  WRITE(batout,*) "!!!!!! iobs:",i," NCINLV:",ztent(i,NCINLV)," inb:",inlv
  ENDIF
ENDDO
! decompte final des obs et des wagons

WRITE(batout,*) " "
WRITE(batout,*) "-  FINAL COUNT:"
WRITE(batout,*) "nb_obs/elevation       = ",nb_obs
WRITE(batout,*) "Wagon nb               = ",kw - kw0
WRITE(batout,*) "Total nb of wagons     = ",kw
WRITE(batout,*) "nb of observations     = ",kobs-kobs0
WRITE(batout,*) "Total nb of observation= ",kobs
WRITE(batout,*) "Total number of radars = ",JPXRADS

call pbclose(nulbufr, iret)
IF (allocated(ztent)) deallocate (ztent)
IF (allocated(ztwag)) deallocate (ztwag)
IF (allocated(zthmask)) deallocate (zthmask)

WRITE(batout,*)

IF (lhook) CALL Dr_Hook('bator_lbufr_radar',1,zhook_handle)
RETURN

END SUBROUTINE bator_lbufr_radar


!**************************************************************************************************
! Subroutine/Function | Iasi
! Source Filename     | bator_decodbufr_mod.F90
! Author              | V. GUIDARD (CNRM/GMAP/OBS)
! Creation Date       |
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           26/02/2008 V. GUIDARD   : fix out of range data
!           04/03/2008 V. GUIDARD   : fix sensor Id
!           17/07/2009 F. Guillaume : new obs selection methods
!           20/08/2009 F. Guillaume : remise en forme de la subroutine
!           30/03/2010 V. GUIDARD   : correctif sur le code qualite utilise
!           05/05/2010 F. Guillaume : adaptation pour traiter le nouveau template (code qualite)
!           30/08/2010 V. Guidard   : nouvelle utilisation des flags
!           04/09/2013 LF. Meunier  : Ajout d'un controle sur l'altitude station
!           24/07/2014 F. Guillaume : adaptation pour production reduite (366 & 500 canaux)
!**************************************************************************************************
SUBROUTINE iasi(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim) :: j, jc, iobs0
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim) ::  num_sat, inddate, subcentre
  INTEGER(KIND=jpib) :: iw0
  INTEGER(KIND=jpim) :: ifov, iscl, iflag
  INTEGER(KIND=jpim), DIMENSION(3) :: iflag_new, iflag_chan
  INTEGER(KIND=jpim) :: first,secon,third,offset_cover
  REAL(KIND=jprd) :: cover, vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb) :: zhook_handle
=======
  REAL(KIND=jprd) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
! PLANCK
! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
  REAL(KIND=jprd), PARAMETER         :: plcon1 = 1.1910659E-10_JPRD
! second plank constant K/cm^-1
  REAL(KIND=jprd), PARAMETER         :: plcon2 = 1.438833_JPRD
!
  INTEGER(KIND=jpim) :: Itruc
  REAL(KIND=jprd)                    :: Wavenumber
  REAL(KIND=jprd)                    :: Planck_Coeffs_1(8461)
  REAL(KIND=jprd)                    :: Planck_Coeffs_2(8461)
  REAL(KIND=jprd)                    :: Radiance, USRadiance
!
  REAL(KIND=jprd)                    ::Channel_Scale_Factor(3,10)
  REAL(KIND=jprd)                    ::ScaleFactor, Denominateur

  IF (lhook) CALL Dr_Hook('IASI',0,zhook_handle)

  DO Itruc = 1,8461
    Wavenumber = 645. + 0.25*(Itruc-1)
    Planck_Coeffs_1(Itruc) = plcon1 * Wavenumber**3
    Planck_Coeffs_2(Itruc) = plcon2 * Wavenumber
  END DO

  iobs0 = kobs

  subcentre = ksec1(16)

  subset : DO j=0,ksup(6)-1

! - recuperation et test du SID
    IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
      num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
      CALL PrintSelect(ts_iasi(num_sat)%t_select,num_sat)
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE subset
    ENDIF

! - controle nbchannels
!   IF (NINT(values(j*kel+tconfig%iindice(031002))) /= tconfig%icheck(1)) THEN
!     iterr(10) = iterr(10) + 1
!     CYCLE subset
!   ENDIF

! - recuperation du Field Of View
    IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
      ifov = NINT(values(j*kel+tconfig%iindice(005043)))+1
      iscl=NINT(values(j*kel+tconfig%iindice(005041)))
    ELSE
      iterr(4) = iterr(4) + 1
      CYCLE subset
    ENDIF

! - selection des observation en FOV et SCANLINE
    IF (.NOT.(SelSclAndFov(iscl,ifov,ts_iasi(num_sat)%t_select))) THEN
      CYCLE subset
    ENDIF

! - controle flag qualite
    iflag_new(:)  = -999
    iflag_chan(:) = 10000
    IF (tconfig%iindice(040020) /= -1) THEN                            ! apply to the new dataflow (iasi2)
      iflag_chan(1) = NINT(values(j*kel+tconfig%iindice(025140)+tconfig%ioffset(1)))
      iflag_new(1)  = NINT(values(j*kel+tconfig%iindice(033060)))
      iflag_chan(2) = NINT(values(j*kel+tconfig%iindice(025140)+tconfig%ioffset(1)+tconfig%ioffset(2)))
      iflag_new(2)  = NINT(values(j*kel+tconfig%iindice(033060)+tconfig%ioffset(2)))
      iflag_chan(3) = NINT(values(j*kel+tconfig%iindice(025140)+tconfig%ioffset(1)+tconfig%ioffset(2)*2))
      iflag_new(3)  = NINT(values(j*kel+tconfig%iindice(033060)+tconfig%ioffset(2)*2))
      IF ((iflag_new(1)==1).OR.(iflag_new(2)==1)) THEN                 ! We only take care of quality flags for bands 1 & 2
        iterr(11) = iterr(11) + 1
        CYCLE subset
      ELSE
        iflag = iflag_new(1)
      ENDIF
    ELSE                                                               ! apply to the first dataflow (iasi)
      IF (values(j*kel+tconfig%iindice(033060)) == rabsi .OR. NINT(values(j*kel+tconfig%iindice(033060))) == 1) THEN
        iterr(11) = iterr(11) + 1
        CYCLE subset
      ELSE
        iflag = NINT(values(j*kel+tconfig%iindice(033060)))
      ENDIF
    ENDIF

! - controle angle zenithal
    IF (values(j*kel+tconfig%iindice(007024)) < 0._jprd .OR. &
        & values(j*kel+tconfig%iindice(007024)) > 75._jprd) THEN
      iterr(15) = iterr(15) + 1
      CYCLE subset
    ENDIF

! - recuperation et controle lat/lon
    vlat=values(j*kel+tconfig%iindice(005001))
    vlon=values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE subset
    ENDIF

! - recuperation et controle date
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE subset
    ENDIF

! - recuperation cloud cover from AVHRR
    IF (tconfig%iindice(040020) /= -1) THEN
      ! case of iasi2 or iasi reduced
      IF (tconfig%ictrlcodage(1) == 340008) THEN  ! calcul de l'offset
        first        = tconfig%iindice(031002)+2*NINT(values(j*kel+tconfig%iindice(031002)))+tconfig%ioffset(4)
        secon        = first+NINT(values(j*kel+first))+tconfig%ioffset(4)
        third        = secon+NINT(values(j*kel+secon))+tconfig%ioffset(4)
        offset_cover = third+NINT(values(j*kel+third))+tconfig%ioffset(3)
      ELSE
        offset_cover = tconfig%iindice(031002)+2*NINT(values(j*kel+tconfig%iindice(031002)))+tconfig%ioffset(3)
      ENDIF
      cover          = values(j*kel+offset_cover)
    ELSE
      ! case of iasi
      cover=RABSO
    ENDIF

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSATEM
    zent(kobs,NCIRFL) = 11111
<<<<<<< HEAD
    zent(kobs,NCIOCH) = 1000 * NINT(values(j*kel+tconfig%iindice(001031))) + NGTHRB
=======
    zent(kobs,NCIOCH) = SubCentre * 1000000 + 1000 * NINT(values(j*kel+tconfig%iindice(001031))) + NGTHRB
>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! ident
    zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007001))  ! hauteur station
    zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCINLV) = ts_iasi(num_sat)%t_select%nbchannels
    zent(kobs,NCIRLN) = ktdlst(1) ! type de codage bufr
    zentsup(kobs,1)   = 16                    ! sensor ID
    zentsup(kobs,2)   = values(j*kel+tconfig%iindice(005040))  ! orbite
    zentsup(kobs,3)   = iscl                  ! scan line
    zentsup(kobs,4)   = values(j*kel+tconfig%iindice(025070))  ! major frame count
    zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007001))  ! hauteur station
    zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007025))  ! solar zenith angle
    zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005022))  ! solar azimuth
    zentsup(kobs,8)   = iflag
    zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007024))   ! satellite zenith angle
    zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005021))  ! azimuth (bearing)
    zentsup(kobs,11)  = ifov                    ! fov
    zentsup(kobs,12)  = cover                   ! cloud cover from AVHRR

    IF (zent(kobs,ncialt) < SATMINALTI) THEN
      zent(kobs,NCIALT) = rabso
      zentsup(kobs,5)   = rabso
    ENDIF
    
    DO Itruc=1,10
      Channel_Scale_Factor(1,Itruc) = values(j*kel+tconfig%iindice(025140)+(Itruc-1)*3)
      Channel_Scale_Factor(2,Itruc) = values(j*kel+tconfig%iindice(025141)+(Itruc-1)*3)
      Channel_Scale_Factor(3,Itruc) = values(j*kel+tconfig%iindice(025142)+(Itruc-1)*3)
    ENDDO

    iw0 = kw
    wagons : DO jc=1,NINT(values(j*kel+tconfig%iindice(031002)))
      IF (values(j*kel+tconfig%iindice(005042)+(jc-1)*2) /= rabsi .AND. &
          & SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+(jc-1)*2)),ts_iasi(num_sat)%t_select)) THEN
        kw           = kw + 1
        zwagon(kw,1) = Varno%rawbt
        zwagon(kw,2) = values(j*kel+tconfig%iindice(005042)+((jc-1)*2))  ! numero de canal
        IF ((zwagon(kw,2)>=iflag_chan(3)).AND.(iflag_new(3)==1)) THEN
          ! case iasi : never happens as channel number is never greater than 10000
          ! case iasi2: if channel in band 3 and bad quality flag for band 3
          zwagon(kw,4)=rabso
        ELSE
          ScaleFactor  = -9
          DO Itruc=1,10
            IF ((zwagon(kw,2) >= Channel_Scale_Factor(1,Itruc)).AND. &
              & (zwagon(kw,2) <= Channel_Scale_Factor(2,Itruc))) THEN
              ScaleFactor = Channel_Scale_Factor(3,Itruc)
              EXIT
            ENDIF
          ENDDO
          USRadiance = values(j*kel+tconfig%iindice(014046)+((jc-1)*2))
          IF (ScaleFactor > 0 .AND. USRadiance > 0) THEN
            Radiance     = USRadiance/(10**ScaleFactor)
            Denominateur = LOG(Planck_Coeffs_1(FLOOR(zwagon(kw,2)+0.5))/Radiance + 1._jprd)
            IF (Denominateur > -0.00001 .AND. Denominateur < 0.00001) THEN
              ! Avoid floating point exception
              kobs      = kobs - 1
              kw        = iw0
              iterr(12) = iterr(12) + 1
              CYCLE subset
            ENDIF
            zwagon(kw,4) = Planck_Coeffs_2(FLOOR(zwagon(kw,2)+0.5_jprd)) / &
                         & (LOG(Planck_Coeffs_1(FLOOR(zwagon(kw,2)+0.5_jprd))/Radiance + 1._jprd))
            IF (zwagon(kw,4) < 150. .OR. zwagon(kw,4) > 350.) THEN
              iterr(13) = iterr(13) + 1
              kobs      = kobs-1
              kw        = iw0
              CYCLE subset
            ENDIF
          ELSE
            ! There is a problem either with ScaleFactor of USRadiance
            IF (zwagon(kw,2)>=iflag_chan(3)) THEN
              ! case iasi : never happens as channel number is never greater than 10000
              ! case iasi2: we are in band 3, so take it easy and discard only this channel
              zwagon(kw,4)=rabso
            ELSE
              print*,vlat,zwagon(kw,2),ScaleFactor,USRadiance
              kw       = iw0
              kobs     = kobs - 1
              iterr(14) = iterr(14) + 1
              CYCLE subset
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO wagons
    IF (kw == iw0) THEN
      kobs = kobs - 1
    ELSE
      zent(kobs,NCINLV) = kw - iw0
    ENDIF
  ENDDO subset

  IF (lhook) CALL Dr_Hook('IASI',1,zhook_handle)

END SUBROUTINE Iasi

!**************************************************************************************************
! Subroutine/Function | Cris
! Source Filename     | bator_decodbufr_mod.F90
! Author              | V. GUIDARD (CNRM/GMAP/OBS)
! Creation Date       | 13 August 2012
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           04/09/2013 LF. Meunier  : Ajout d'un controle sur l'altitude station
!**************************************************************************************************
SUBROUTINE Cris(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim) ::  num_sat, inddate, subcentre
  INTEGER(KIND=jpib) :: iw0
  INTEGER(KIND=jpim) :: ifov, iscl, iflag, ifor
  INTEGER(KIND=jpim), DIMENSION(3) :: iflag_new, iflag_chan
  REAL(KIND=jprd) :: cover, vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb) :: zhook_handle
=======
  REAL(KIND=jprd) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
! PLANCK
! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
  REAL(KIND=jprd), PARAMETER         :: plcon1 = 1.1910659E-10_JPRD
! second plank constant K/cm^-1
  REAL(KIND=jprd), PARAMETER         :: plcon2 = 1.438833_JPRD
!
  INTEGER(KIND=jpim) :: Itruc
  REAL(KIND=jprd)                    :: Wavenumber
  REAL(KIND=jprd)                    :: Planck_Coeffs_1(1305)
  REAL(KIND=jprd)                    :: Planck_Coeffs_2(1305)
  REAL(KIND=jprd)                    :: Radiance
  REAL(KIND=jprd)                    :: Denominateur
  REAL(KIND=jprd)                    :: eps_cris=0.000001

  IF (lhook) CALL Dr_Hook('CrIS',0,zhook_handle)

  DO Itruc = 1,713
    Wavenumber = 650. + 0.625*(Itruc-1)
    Planck_Coeffs_1(Itruc) = plcon1 * Wavenumber**3
    Planck_Coeffs_2(Itruc) = plcon2 * Wavenumber
  ENDDO
  DO Itruc = 714,1146
    Wavenumber = 1210. + 1.25*(Itruc-714)
    Planck_Coeffs_1(Itruc) = plcon1 * Wavenumber**3
    Planck_Coeffs_2(Itruc) = plcon2 * Wavenumber
  ENDDO
  DO Itruc = 1147,1305
    Wavenumber = 2155. + 2.5*(Itruc-1147)
    Planck_Coeffs_1(Itruc) = plcon1 * Wavenumber**3
    Planck_Coeffs_2(Itruc) = plcon2 * Wavenumber
  ENDDO
  iobs0 = kobs

  subcentre = ksec1(16)

  subset : DO j=0,ksup(6)-1

! - recuperation et test du SID
    IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
      num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
      CALL PrintSelect(ts_cris(num_sat)%t_select,num_sat)
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE subset
    ENDIF

! - controle nbchannels
    IF (NINT(values(j*kel+tconfig%iindice(031002))) /= tconfig%icheck(1)) THEN
      iterr(10) = iterr(10) + 1
      CYCLE subset
    ENDIF

! - recuperation du Field Of View
    IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(005041)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(005045)) /= rabsi) THEN
      ifor = NINT(values(j*kel+tconfig%iindice(005045)))
      ifov = NINT(values(j*kel+tconfig%iindice(005043))) + (ifor-1)*9
      iscl = NINT(values(j*kel+tconfig%iindice(005041)))
    ELSE
      iterr(4) = iterr(4) + 1
      CYCLE subset
    ENDIF

! - selection des observation en FOV et SCANLINE
    IF (.NOT.(SelSclAndFov(iscl,ifov,ts_cris(num_sat)%t_select))) THEN
! Proposition 1 : tous les fov, 1 for sur 2 (i.e. nbr de pixels / 2)
! --> encore trop de donnees
!    IF (MODULO(iscl,2) == 0) THEN
!      IF (MODULO(ifor,2) == 0) THEN
!        CYCLE subset
!      ENDIF
!    ELSE
!      IF (MODULO(ifor,2) == 1) THEN
!        CYCLE subset
!      ENDIF
!    ENDIF
! Proposition 2 : 1 fov par for, tous les for (i.e. nbr de pixels / 9)
!    IF (NINT(values(j*kel+tconfig%iindice(005043))) /= 5) THEN
      CYCLE subset
    ENDIF

! - controle flag qualite
    iflag_new(:)  = -999
    iflag_chan(:) = 10000
    iflag_chan(1) = NINT(values(j*kel+tconfig%iindice(006029)))!+tconfig%ioffset(1)))
    iflag_new(1)  = NINT(values(j*kel+tconfig%iindice(033077)))
    !iflag_chan(2) = NINT(values(j*kel+tconfig%iindice(025140)+tconfig%ioffset(1)+tconfig%ioffset(2)))
    !iflag_new(2)  = NINT(values(j*kel+tconfig%iindice(033060)+tconfig%ioffset(2)))
    !iflag_chan(3) = NINT(values(j*kel+tconfig%iindice(025140)+tconfig%ioffset(1)+tconfig%ioffset(2)*2))
    !iflag_new(3)  = NINT(values(j*kel+tconfig%iindice(033060)+tconfig%ioffset(2)*2))
    !  IF ((iflag_new(1)==1).OR.(iflag_new(2)==1)) THEN                 ! We only take care of quality flags for bands 1 & 2
    !    iterr(11) = iterr(11) + 1
    !    CYCLE subset
    !  ELSE
        iflag = iflag_new(1)
    !  ENDIF

! - recuperation et controle lat/lon
    vlat=values(j*kel+tconfig%iindice(005001))
    vlon=values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE subset
    ENDIF

! - recuperation et controle date
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE subset
    ENDIF

! - recuperation cloud cover from VIIRS
    cover=RABSO ! not present for now

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSATEM
    zent(kobs,NCIRFL) = 11111
<<<<<<< HEAD
    zent(kobs,NCIOCH) = 1000 * NINT(values(j*kel+tconfig%iindice(001033))) + NGTHRB
=======
    zent(kobs,NCIOCH) = SubCentre * 1000000 + 1000 * NINT(values(j*kel+tconfig%iindice(001033))) + NGTHRB
>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! ident
    zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007002)) ! hauteur station
    zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCINLV) = ts_cris(num_sat)%t_select%nbchannels
    zent(kobs,NCIRLN) = ktdlst(1) ! type de codage bufr
    zentsup(kobs,1)   = 27                    ! sensor ID
    zentsup(kobs,2)   = values(j*kel+tconfig%iindice(005040))  ! orbite
    zentsup(kobs,3)   = iscl                  ! scan line
    zentsup(kobs,4)   = RABSO ! values(j*kel+tconfig%iindice(025070))  ! major frame count
    zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007002))  ! hauteur station
    zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007025))  ! solar zenith angle
    zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005022))  ! solar azimuth
    zentsup(kobs,8)   = iflag
    zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007024))   ! satellite zenith angle
    zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005021))  ! azimuth (bearing)
    zentsup(kobs,11)  = ifov                    ! fov
    zentsup(kobs,12)  = cover                   ! cloud cover from AVHRR

    IF (zent(kobs,ncialt) < SATMINALTI) THEN
      zent(kobs,NCIALT) = rabso
      zentsup(kobs,5)   = rabso
    ENDIF
    
   iw0 = kw
    wagons : DO jc=1,NINT(values(j*kel+tconfig%iindice(031002)))
      IF (values(j*kel+tconfig%iindice(005042)+(jc-1)*2) /= rabsi .AND. &
          & SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+(jc-1)*2)),ts_cris(num_sat)%t_select)) THEN
        kw           = kw + 1
        zwagon(kw,1) = Varno%rawbt
        zwagon(kw,2) = values(j*kel+tconfig%iindice(005042)+((jc-1)*2))  ! numero de canal
        Radiance = values(j*kel+tconfig%iindice(014044)+((jc-1)*2))/100.
        IF (Radiance < eps_cris) THEN
          ! Avoid floating point exception
          !kobs      = kobs - 1
          !kw        = iw0
          zwagon(kw,4) = RABSO
          iterr(14) = iterr(14) + 1
          !CYCLE subset
        ELSE
          Denominateur = LOG(Planck_Coeffs_1(FLOOR(zwagon(kw,2)+0.5))/Radiance + 1._jprd)
          IF (ABS(Denominateur) < eps_cris) THEN
            ! Avoid floating point exception
            kobs      = kobs - 1
            kw        = iw0
            iterr(12) = iterr(12) + 1
            CYCLE subset
          ENDIF
          zwagon(kw,4) = Planck_Coeffs_2(FLOOR(zwagon(kw,2)+0.5_jprd)) / Denominateur
          IF (zwagon(kw,4) < 150. .OR. zwagon(kw,4) > 350.) THEN
            iterr(13) = iterr(13) + 1
            kobs      = kobs-1
            kw        = iw0
            CYCLE subset
          ENDIF
        ENDIF
      ENDIF
    ENDDO wagons
    IF (kw == iw0) THEN
      kobs = kobs - 1
    ELSE
      zent(kobs,NCINLV) = kw - iw0
    ENDIF
  ENDDO subset

!  ts_cris(num_sat)%t_select%NbChannels=300

  IF (lhook) CALL Dr_Hook('CrIS',1,zhook_handle)

END SUBROUTINE Cris

!**************************************************************************************************
! Subroutine/Function | Ssmis
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 01/03/2007
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
!           01/07/2009 F. Guillaume : obs selection changed
!           14/08/2009 F. Guillaume : remise en forme de la subroutine
!**************************************************************************************************
SUBROUTINE Ssmis(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim)                :: j, jc, iobs0, kw0
  INTEGER(KIND=jpim)                :: ifov,iscl,num_sat,sid_prov,inddate
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  REAL(KIND=jprd)                   :: vlat, vlon
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('SSMIS',0,zhook_handle)

  iobs0 = kobs


  DO j=0,ksup(6)-1

! - recuperation et test du SID
    IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
      sid_prov = NINT(values(j*kel+tconfig%iindice(001007)))
      SELECT CASE (ts_ssmis(sid_prov)%t_satsid%ModSid)
      CASE (-1)
        num_sat = sid_prov
      CASE (-9)
        iterr(2) = iterr(2) + 1
        CYCLE
      CASE DEFAULT
        num_sat = ts_ssmis(sid_prov)%t_satsid%ModSid
        CALL PrintSelect(ts_ssmis(sid_prov)%t_satsid,sid_prov)
      END SELECT
      CALL PrintSelect(ts_ssmis(sid_prov)%t_select,sid_prov)
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF

! - recuperation du Field Of View et Scanline Number
    IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
      ifov = NINT(values(j*kel+tconfig%iindice(005043)))
      iscl = NINT(values(j*kel+tconfig%iindice(005041)))
    ELSE
      iterr(4) = iterr(4) + 1
      CYCLE
    ENDIF

! - selection des observations en FOV et SCANLINE
    IF (.NOT.(SelSclAndFov(iscl,ifov,ts_ssmis(sid_prov)%t_select))) THEN
      CYCLE
    ENDIF

! - recuperation et controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! - controle de la date
    inddate = tconfig%iindice(004001)
    IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

    kobs = kobs + 1

    zent(kobs,NCIOTP) = NSATEM
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = NGTHRB
    WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! identite satellite
    zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
    zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = ksec1(5)               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

    zentsup(kobs,1)   = 10                     ! type de capteur
    zentsup(kobs,2)   = iscl                   ! scan line
    zentsup(kobs,3)   = ifov                   ! fov
    zentsup(kobs,4)   = NINT(values(j*kel+tconfig%iindice(013040))) ! flag de surface
    zentsup(kobs,5)   = 5                      ! signification verticale

    kw0 = 0

    DO jc=0,tconfig%icheck(1) - 1
      IF (ALL(values(j*kel+tconfig%iindice(005042)+jc*4:j*kel+tconfig%iindice(012163)+jc*4) /= rabsi) .AND. &
          & SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+jc*4)),ts_ssmis(sid_prov)%t_select)) THEN
        kw0                = kw0 + 1
        zwagon((kw0+kw),1) = Varno%rawbt
        zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(005042)+jc*4)      ! numero de canal
        zwagon((kw0+kw),4) = values(j*kel+tconfig%iindice(012163)+jc*4)      ! temperatures de brillance
        zwagon((kw0+kw),5) = 2063
      ENDIF
    ENDDO

! - il faut au moins un niveau correct pour valider l'observation
    IF (kw0 == 0) THEN
      kobs = kobs - 1
      iterr(7) = iterr(7) + 1
    ELSE
      kw = kw + kw0
      zent(kobs,NCINLV) = kw0
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('SSMIS',1,zhook_handle)

END SUBROUTINE Ssmis

!**************************************************************************************************
! Subroutine/Function | Aeolus (from bufr2odb_aeolus.F90)
! Source Filename     | bator_decodbufr_mod.F90
! Author              | V. Pourret
! Creation Date       | 2017
!--------------------------------------------------------------------------------------------------
! Description :
!--------------------------------------------------------------------------------------------------
! History :
<<<<<<< HEAD
=======
!           10/12/2017 V. Pourret rewriting
>>>>>>> mf-CY46T1_bf.02
!**************************************************************************************************

SUBROUTINE Aeolus(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  TYPE(TDate) :: tBufrDate,tObsDate
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim)                :: iChannel,iCloudType
  INTEGER(KIND=jpib)                :: iTimeIncrement
  INTEGER,DIMENSION(6)              :: ObsDateArray
  INTEGER(KIND=jpim)                :: j, iobs0, kw0, iflag, iObsID
  INTEGER(KIND=jpim)                :: ifov,iscl,num_sat,sid_prov,inddate
  INTEGER(KIND=jpim)                :: nrows_aeolus_hdr,retrtype, report_status
  INTEGER(KIND=jpim)                :: report_event1,QC_event,datum_status,datum_event1
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: vlat, vlon, hloswe,hlosw,dwdbr,br
  REAL(KIND=jprb)                   :: height, azimuth,Pref,Tref,dwdp,dwdt
  REAL(KIND=jprb)                   :: zhook_handle
  LOGICAL                           :: reject_flag
=======
  REAL(KIND=jprd)                   :: vlat, vlon, hloswe,hlosw,dwdbr,br
  REAL(KIND=jprd)                   :: zhook_handle,Pref,Tref,dwdp,dwdt
  REAL(KIND=jprd)                   :: height, azimuth
  LOGICAL                           :: reject_flag1, reject_flag2
>>>>>>> mf-CY46T1_bf.02
! - types de canaux dans le  BUFR
  INTEGER, PARAMETER    :: BUFR_Mie = 0
  INTEGER, PARAMETER    :: BUFR_Ray = 1
! - classification dans le BUFR
  INTEGER, PARAMETER    :: BUFR_clear  = 0
  INTEGER, PARAMETER    :: BUFR_cloudy = 1
! parametres pour ODB
  integer,   parameter   :: obstype     = 15         !LIDAR
  integer,   parameter   :: codetype    = 187        !Doppler Wind Lidar
  integer,   parameter   :: varno       = 187        !HLS
  integer,   parameter   :: sensor      = 130        !sensor
  integer,   parameter   :: vertco_type = 2          !geop. height
  integer,   parameter   :: groupid     = 46         !Doppler Wind Lidar
  integer,   parameter   :: reportype   = 45001      !AEOLUS HLOS Wind Level 2B
  integer,   parameter   :: distribtype = 0          !type of distribution
  integer,   parameter   :: ncols_aeolus_hdr=13      !Aeolus hdr table number of cols
  integer,   parameter   :: ncols_aeolus_body=7      !Aeolus body table number of cols
  integer,   parameter   :: ncols_aeolus_sat=1       !Aeolus sat table number of cols
  integer,   parameter   :: ncols_aeolus_errstat=2   !Aeolus errstat table number of cols
  integer,   parameter   :: ncols_aeolus_auxmet=6    !Aeolus auxmet table number of cols
! - les observations sont permises dans ODB si les estimations d'erreur sont inférieures
! - aux seuils
  REAL, PARAMETER    :: error_est_threshold_Mie = 3.  ! m/s
  REAL, PARAMETER    :: error_est_threshold_Ray = 8.  ! m/s
  REAL, PARAMETER    :: deg2rad = 3.14159265359/180. 
  
  IF (lhook) CALL Dr_Hook('AEOLUS',0,zhook_handle)
!  print *," lecture BUFR AEOLUS" 
  iobs0 = kobs
  nrows_aeolus_hdr=ksup(6)

! - allocation des tables   
  ALLOCATE(aeolus_hdr(nrows_aeolus_hdr,0:ncols_aeolus_hdr))
  aeolus_hdr=rabso
  ALLOCATE(aeolus_body(nrows_aeolus_hdr,0:ncols_aeolus_body))
  aeolus_body=rabso
  ALLOCATE(aeolus_errstat(nrows_aeolus_hdr,0:ncols_aeolus_errstat))
  aeolus_errstat=rabso
  ALLOCATE(aeolus_sat(nrows_aeolus_hdr,0:ncols_aeolus_sat))
  aeolus_sat=rabso
  ALLOCATE(aeolus_auxmet(nrows_aeolus_hdr,0:ncols_aeolus_auxmet))
  aeolus_auxmet=rabso
  
  kw0=kw
  DO j=0,ksup(6)-1
!    print *," lecture BUFR sequence n° ",j+1 
! - recuperation du CONFIDENCE FLAG
    iflag = NINT(values(j*kel+tconfig%iindice(025187)))
    IF (iflag>0) THEN 
      iterr(7) = iterr(7) + 1
      CYCLE
    ENDIF

! - recuperation et test du SID
    IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
      num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF

! - calcul et controle de la date
    inddate = tconfig%iindice(004001)
    iTimeIncrement=INT(values(j*kel+tconfig%iindice(004016)))
    IF (ANY(values(j*kel+inddate:j*kel+inddate+5) == rabsi) ) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF
    tBufrDate=NewDate(INT(values(j*kel+inddate:j*kel+inddate+5)))
    tObsDate=AddDate(tBufrDate,iTimeIncrement)
    ObsDateArray=ReturnDateArray(tObsDate)
    IF (.NOT.(VerifDate(ObsDateArray(:),TabSlots))) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF
    
! - recuperation du ADM RECEIVER CHANNEL
    iChannel = NINT(values(j*kel+tconfig%iindice(005069)))

! - recuperation de Observation identifier
    iObsID=values(j*kel+tconfig%iindice(005070))

! - recuperation du LIDAR L2B CLASS TYPE et test du icloudtype
    iCloudType = NINT(values(j*kel+tconfig%iindice(040036)))
    IF (iCloudType>1) THEN
      iterr(7) = iterr(7) + 1
      CYCLE
    ENDIF

! - recuperation de l'erreur
    hloswe = values(j*kel+tconfig%iindice(040031))
<<<<<<< HEAD

! - rejet de l'obs si l'erreur est trop grande ou si Mie-ciel clair ou si Rayleigh-nuageux
    reject_flag=.false.
    IF (iChannel .eq. BUFR_Mie) then 
      IF ((hloswe .GT. error_est_threshold_Mie) .OR. &
         (iCloudType .EQ. BUFR_clear) ) then
        reject_flag=.true.
      ENDIF          
    ELSEIF (iChannel .eq. BUFR_Ray) then
      IF ((hloswe .GT. error_est_threshold_Ray) .OR. &
         (iCloudType .EQ. BUFR_cloudy) ) then
        reject_flag=.true.
      ENDIF        
    ELSE
      iterr(7) = iterr(7) + 1
      CYCLE
    ENDIF

! - recuperation et controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(4) = iterr(4) + 1
      CYCLE
    ENDIF

! - recuperation de Height
    height= values(j*kel+tconfig%iindice(007071))
!    print *, "hauteur en m ",height    
!   calcul de la hauteur géopotentiel    
    height=geom_to_geop(height,vlat)   
!     height=RG*geom_to_geop(height,vlat)
!    print *, "hauteur en mgp ",height 
 
! - recuperation de Azimuth
    azimuth= values(j*kel+tconfig%iindice(005021))*deg2rad

! - recuperation de HLOSW 
    hlosw = values(j*kel+tconfig%iindice(040030))

    IF ( height==rabsi .OR. azimuth==rabsi .OR. hlosw==rabsi) THEN
        iterr(7) = iterr(7) + 1
       CYCLE
    ENDIF

! - recuperation des donnees pour la correction modèle
    Pref = values(j*kel+tconfig%iindice(010004))
    Tref = values(j*kel+tconfig%iindice(012001))
    br   = values(j*kel+tconfig%iindice(040037))
    dwdp = values(j*kel+tconfig%iindice(040032))
    dwdt = values(j*kel+tconfig%iindice(040033))
    dwdbr= values(j*kel+tconfig%iindice(040034))


    kobs = kobs + 1
    kw=kw+1
    if (kobs .ne. kw) print*,"kw = ", kw," et kobs = ",kobs
! - remplissage des tableaux odb
    retrtype=iCloudType*100000000 + iChannel*10000000 + kfic *100000 + iObsID
    IF (reject_flag) THEN
        !note, même rejete l'obs pourra être monitorée, i.e. O-B departures produced
        QC_event=3
        report_status = 2**(QC_event-1) !report_status@hdr, event 3=rejected
        QC_event=2
        report_event1 = 2**(QC_event-1) !report_event1@hdr, event 2= all rejected
        QC_event=3
        datum_status = 2**(QC_event-1) !datum_status@body, event 3=rejected
        QC_event=10
        datum_event1 = 2**(QC_event-1) !datum_event1@body, event 10=too big observation error
    ELSE
        report_status = 0   !report_status@hdr, nothing flagged
        report_event1 = 0   !report_event1@hdr, nothing flagged
        datum_status  = 0   !datum_status@body, nothing flagged
        datum_event1  = 0   !datum_event1@body, nothing flagged
    END IF    

!   Create hdr et sat
    !1-tableau des besoins            
    aeolus_hdr(kobs-iobs0,1)=vlat !lat
    aeolus_hdr(kobs-iobs0,2)=vlon !lon
    aeolus_hdr(kobs-iobs0,3)=ObsDateArray(1)*10000+ObsDateArray(2)*100+ObsDateArray(3) ! date
    aeolus_hdr(kobs-iobs0,4)=ObsDateArray(4)*10000+ObsDateArray(5)*100+ObsDateArray(6) ! time
    aeolus_hdr(kobs-iobs0,5)=kobs-iobs0 ! seqno
    aeolus_hdr(kobs-iobs0,6)=groupid ! groupid
    aeolus_hdr(kobs-iobs0,7)=reportype ! reportype
    aeolus_hdr(kobs-iobs0,8)=obstype ! obstype
    aeolus_hdr(kobs-iobs0,9)=codetype ! codetype
    aeolus_hdr(kobs-iobs0,10)=retrtype ! retrtype
    aeolus_hdr(kobs-iobs0,11)=distribtype ! distribtype
    aeolus_hdr(kobs-iobs0,12)=report_status ! report_status
    aeolus_hdr(kobs-iobs0,13)=report_event1 ! report_event1
    aeolus_sat(kobs-iobs0,1)=azimuth !azimuth
    !2-equivalent bator
    ZENT(kobs,NCIOTP)=aeolus_hdr(kobs-iobs0,8) ! observation type
    ZENT(kobs,NCIRFL)=11111                    ! ??? code qualité
    ZENT(kobs,NCIOCH)=nint(values(j*kel+tconfig%iindice(001033)))*1000 + codetype  ! ??? centre d'origine
    ZENT(kobs,NCIDAT)=aeolus_hdr(kobs-iobs0,3) ! date
    ZENT(kobs,NCIETM)=aeolus_hdr(kobs-iobs0,4) ! time
    ZENT(kobs,NCILAT)=aeolus_hdr(kobs-iobs0,1) ! lat
    ZENT(kobs,NCILON)=aeolus_hdr(kobs-iobs0,2) ! lon
    ZENT(kobs,NCINLV)=1                        ! number of bodies per hdr
    ZENT(kobs,NCISTD) = ksec1(5)               ! ??? numero d'amendement
    ZENT(kobs,NCIRLN) = ktdlst(1)              ! ??? type de codage bufr
    ZENTSUP(kobs,1)=sensor                     ! sensor
    ZENTSUP(kobs,2)=aeolus_hdr(kobs-iobs0,6)   ! groupid
    ZENTSUP(kobs,3)=aeolus_hdr(kobs-iobs0,7)   ! reportype 
    ZENTSUP(kobs,4)=aeolus_hdr(kobs-iobs0,9)   ! codetype
    ZENTSUP(kobs,5)=aeolus_hdr(kobs-iobs0,10)  ! retrtype
    ZENTSUP(kobs,6)=aeolus_hdr(kobs-iobs0,11)  ! distribtype
    ZENTSUP(kobs,7)=aeolus_hdr(kobs-iobs0,12)  ! report_status
    ZENTSUP(kobs,8)=aeolus_hdr(kobs-iobs0,13)  ! report_event1
    ZENTSUP(kobs,9)=aeolus_sat(kobs-iobs0,1)   ! azimuth

!   Create body et errstat
    !1-tableau des besoins       
    aeolus_body(kobs-iobs0,1)=hlosw !obsvalue
    aeolus_body(kobs-iobs0,2)=height !vertco_reference_1
!    aeolus_body(kobs-iobs0,3)=1 !entryno
    aeolus_body(kobs-iobs0,4)=varno !varno
    aeolus_body(kobs-iobs0,5)=vertco_type !vert_cotype
    aeolus_body(kobs-iobs0,6)=datum_status ! datum_status
    aeolus_body(kobs-iobs0,7)=datum_event1 ! datum_event1  
    aeolus_errstat(kobs-iobs0,1)=hloswe !obs_error
    aeolus_errstat(kobs-iobs0,2)=hloswe !final_obs_error
    !2-equivalent bator
    ZWAGON(kw,NCIVNM)=aeolus_body(kobs-iobs0,4)      ! varno
    ZWAGON(kw,NCIPPP)=aeolus_body(kobs-iobs0,2)      ! vertco_reference_1
    ZWAGON(kw,NCIPRL)=aeolus_body(kobs-iobs0,5)      ! vertco_type
    ZWAGON(kw,NCIVAR)=aeolus_body(kobs-iobs0,1)      ! obsvalue
    ZWAGON(kw,NCIFLG)=aeolus_body(kobs-iobs0,7)      ! datum_event1  
    ZWAGON(kw,6)=aeolus_body(kobs-iobs0,6)           ! datum_status
    ZWAGON(kw,7)=aeolus_errstat(kobs-iobs0,1)        ! obs_error
    ZWAGON(kw,8)=aeolus_errstat(kobs-iobs0,2)        ! final_obs_error


!   Create auxmet pour plus tard : correction par dev limité
    aeolus_auxmet(kobs-iobs0,1)=Tref !Température du CEP
    aeolus_auxmet(kobs-iobs0,2)=Pref !Pression su CEP
    aeolus_auxmet(kobs-iobs0,3)=br   !backscattering ratio
    aeolus_auxmet(kobs-iobs0,4)=dwdt !sensibilité de hlosw à la tempé
    aeolus_auxmet(kobs-iobs0,5)=dwdp !sensibilité de hlosw à la pression
    aeolus_auxmet(kobs-iobs0,6)=dwdbr  !densibilite de hlosw au backscattering ratio

!    print *, "fichier : ",kfic,",obs numero ",kobs,", sequence dans le BUFR : ",kobs-iobs0    
!    print *, "aeolus_hdr : ", aeolus_hdr(kobs-iobs0,:)
!    print*,  "retrtype : ",retrtype," = ",iCloudType," ",iChannel," ",kfic," ",iObsID
!    print *, "aeolus_body : ", aeolus_body(kobs-iobs0,:)
!    print *, "aeolus_sat : ", aeolus_sat(kobs-iobs0,:)
!    print *, "aeolus_errstat : ", aeolus_errstat(kobs-iobs0,:)
!    print *, "aeolus_auxmet : ", aeolus_auxmet(kobs-iobs0,:)

=======

! - rejet de l'obs si l'erreur est trop grande ou si Mie-ciel clair ou si Rayleigh-nuageux
    reject_flag1=.false.
    reject_flag2=.false.
    IF (iChannel .eq. BUFR_Mie) then 
      IF (hloswe .GT. error_est_threshold_Mie) then
        reject_flag1=.true.
      ENDIF
      IF  (iCloudType .EQ. BUFR_clear) then
        reject_flag2=.true.
      ENDIF          
    ELSEIF (iChannel .eq. BUFR_Ray) then
      IF (hloswe .GT. error_est_threshold_Ray) then
        reject_flag1=.true.      
      ENDIF
      IF (iCloudType .EQ. BUFR_cloudy)  then
        reject_flag2=.true.
      ENDIF        
    ELSE
      iterr(7) = iterr(7) + 1
      CYCLE
    ENDIF

! - recuperation et controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(4) = iterr(4) + 1
      CYCLE
    ENDIF

! - recuperation de Height
    height= values(j*kel+tconfig%iindice(007071))
!    print *, "hauteur en m ",height    
!   calcul de la hauteur géopotentiel    
    height=geom_to_geop(height,vlat)   
!     height=RG*geom_to_geop(height,vlat)
!    print *, "hauteur en mgp ",height 
 
! - recuperation de Azimuth
    azimuth= values(j*kel+tconfig%iindice(005021))*deg2rad

! - recuperation de HLOSW 
    hlosw = values(j*kel+tconfig%iindice(040030))

    IF ( height==rabsi .OR. azimuth==rabsi .OR. hlosw==rabsi) THEN
        iterr(7) = iterr(7) + 1
       CYCLE
    ENDIF

! - recuperation des donnees pour la correction modèle
    Pref = values(j*kel+tconfig%iindice(010004))
    Tref = values(j*kel+tconfig%iindice(012001))
    br   = values(j*kel+tconfig%iindice(040037))
    dwdp = values(j*kel+tconfig%iindice(040032))
    dwdt = values(j*kel+tconfig%iindice(040033))
    dwdbr= values(j*kel+tconfig%iindice(040034))


    kobs = kobs + 1
    kw=kw+1
    if (kobs .ne. kw) print*,"kw = ", kw," et kobs = ",kobs
! - remplissage des tableaux odb
    retrtype=iCloudType*100000000 + iChannel*10000000 + kfic *100000 + iObsID
    report_status = 0   !report_status@hdr, nothing flagged
    report_event1 = 0   !report_event1@hdr, nothing flagged
    datum_status  = 0   !datum_status@body, nothing flagged
    datum_event1  = 0   !datum_event1@body, nothing flagged


!note, même rejete l'obs pourra être monitorée, i.e. O-B departures produced
    IF (reject_flag2) THEN
        QC_event=3
        report_status = 2**(QC_event-1) !report_status@hdr, event 3=rejected
        QC_event=2
        report_event1 = 2**(QC_event-1) !report_event1@hdr, event 2= all rejected
        QC_event=3
        datum_status = 2**(QC_event-1) !datum_status@body, event 3=rejected
        QC_event=20
        datum_event1 = 2**(QC_event-1) !datum_event1@body, event 20= DATUM REJECTED DUE TO REJECTED REPORT
    ENDIF   
 
    IF (reject_flag1) THEN
        QC_event=3
        report_status = 2**(QC_event-1) !report_status@hdr, event 3=rejected
        QC_event=2
        report_event1 = 2**(QC_event-1) !report_event1@hdr, event 2= all rejected
        QC_event=3
        datum_status = 2**(QC_event-1) !datum_status@body, event 3=rejected
        QC_event=10
        datum_event1 = datum_event1 +  2**(QC_event-1) !datum_event1@body, event 10=too big observation error
    ENDIF    

!   Create hdr et sat
    !1-tableau des besoins            
    aeolus_hdr(kobs-iobs0,1)=vlat !lat
    aeolus_hdr(kobs-iobs0,2)=vlon !lon
    aeolus_hdr(kobs-iobs0,3)=ObsDateArray(1)*10000+ObsDateArray(2)*100+ObsDateArray(3) ! date
    aeolus_hdr(kobs-iobs0,4)=ObsDateArray(4)*10000+ObsDateArray(5)*100+ObsDateArray(6) ! time
    aeolus_hdr(kobs-iobs0,5)=kobs-iobs0 ! seqno
    aeolus_hdr(kobs-iobs0,6)=groupid ! groupid
    aeolus_hdr(kobs-iobs0,7)=reportype ! reportype
    aeolus_hdr(kobs-iobs0,8)=obstype ! obstype
    aeolus_hdr(kobs-iobs0,9)=codetype ! codetype
    aeolus_hdr(kobs-iobs0,10)=retrtype ! retrtype
    aeolus_hdr(kobs-iobs0,11)=distribtype ! distribtype
    aeolus_hdr(kobs-iobs0,12)=report_status ! report_status
    aeolus_hdr(kobs-iobs0,13)=report_event1 ! report_event1
    aeolus_sat(kobs-iobs0,1)=azimuth !azimuth
    !2-equivalent bator
    ZENT(kobs,NCIOTP)=aeolus_hdr(kobs-iobs0,8) ! observation type
    ZENT(kobs,NCIRFL)=11111                    ! ??? code qualité
    ZENT(kobs,NCIOCH)=nint(values(j*kel+tconfig%iindice(001033)))*1000 + codetype  ! ??? centre d'origine
    ZENT(kobs,NCIDAT)=aeolus_hdr(kobs-iobs0,3) ! date
    ZENT(kobs,NCIETM)=aeolus_hdr(kobs-iobs0,4) ! time
    ZENT(kobs,NCILAT)=aeolus_hdr(kobs-iobs0,1) ! lat
    ZENT(kobs,NCILON)=aeolus_hdr(kobs-iobs0,2) ! lon
    ZENT(kobs,NCINLV)=1                        ! number of bodies per hdr
    ZENT(kobs,NCISTD) = ksec1(5)               ! ??? numero d'amendement
    ZENT(kobs,NCIRLN) = ktdlst(1)              ! ??? type de codage bufr
    ZENTSUP(kobs,1)=sensor                     ! sensor
    ZENTSUP(kobs,2)=aeolus_hdr(kobs-iobs0,6)   ! groupid
    ZENTSUP(kobs,3)=aeolus_hdr(kobs-iobs0,7)   ! reportype 
    ZENTSUP(kobs,4)=aeolus_hdr(kobs-iobs0,9)   ! codetype
    ZENTSUP(kobs,5)=aeolus_hdr(kobs-iobs0,10)  ! retrtype
    ZENTSUP(kobs,6)=aeolus_hdr(kobs-iobs0,11)  ! distribtype
    ZENTSUP(kobs,7)=aeolus_hdr(kobs-iobs0,12)  ! report_status
    ZENTSUP(kobs,8)=aeolus_hdr(kobs-iobs0,13)  ! report_event1
    ZENTSUP(kobs,9)=aeolus_sat(kobs-iobs0,1)   ! azimuth

!   Create body et errstat
    !1-tableau des besoins       
    aeolus_body(kobs-iobs0,1)=hlosw !obsvalue
    aeolus_body(kobs-iobs0,2)=height !vertco_reference_1
!    aeolus_body(kobs-iobs0,3)=1 !entryno
    aeolus_body(kobs-iobs0,4)=varno !varno
    aeolus_body(kobs-iobs0,5)=vertco_type !vert_cotype
    aeolus_body(kobs-iobs0,6)=datum_status ! datum_status
    aeolus_body(kobs-iobs0,7)=datum_event1 ! datum_event1  
    aeolus_errstat(kobs-iobs0,1)=hloswe !obs_error
    aeolus_errstat(kobs-iobs0,2)=hloswe !final_obs_error
    !2-equivalent bator
    ZWAGON(kw,NCIVNM)=aeolus_body(kobs-iobs0,4)      ! varno
    ZWAGON(kw,NCIPPP)=aeolus_body(kobs-iobs0,2)      ! vertco_reference_1
    ZWAGON(kw,NCIPRL)=aeolus_body(kobs-iobs0,5)      ! vertco_type
    ZWAGON(kw,NCIVAR)=aeolus_body(kobs-iobs0,1)      ! obsvalue
    ZWAGON(kw,NCIFLG)=aeolus_body(kobs-iobs0,7)      ! datum_event1  
    ZWAGON(kw,6)=aeolus_body(kobs-iobs0,6)           ! datum_status
    ZWAGON(kw,7)=aeolus_errstat(kobs-iobs0,1)        ! obs_error
    ZWAGON(kw,8)=aeolus_errstat(kobs-iobs0,2)        ! final_obs_error


!   Create auxmet pour plus tard : correction par dev limité
    aeolus_auxmet(kobs-iobs0,1)=Tref !Température du CEP
    aeolus_auxmet(kobs-iobs0,2)=Pref !Pression su CEP
    aeolus_auxmet(kobs-iobs0,3)=br   !backscattering ratio
    aeolus_auxmet(kobs-iobs0,4)=dwdt !sensibilité de hlosw à la tempé
    aeolus_auxmet(kobs-iobs0,5)=dwdp !sensibilité de hlosw à la pression
    aeolus_auxmet(kobs-iobs0,6)=dwdbr  !densibilite de hlosw au backscattering ratio

!    print *, "fichier : ",kfic,",obs numero ",kobs,", sequence dans le BUFR : ",kobs-iobs0    
!    print *, "aeolus_hdr : ", aeolus_hdr(kobs-iobs0,:)
!    print*,  "retrtype : ",retrtype," = ",iCloudType," ",iChannel," ",kfic," ",iObsID
!    print *, "aeolus_body : ", aeolus_body(kobs-iobs0,:)
!    print *, "aeolus_sat : ", aeolus_sat(kobs-iobs0,:)
!    print *, "aeolus_errstat : ", aeolus_errstat(kobs-iobs0,:)
!    print *, "aeolus_auxmet : ", aeolus_auxmet(kobs-iobs0,:)

>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! identite satellite
    



! - feinte de sortie pour debuggage
!    kw=0
!    kobs=0

  ENDDO

  DEALLOCATE(aeolus_hdr)
  DEALLOCATE(aeolus_body)
  DEALLOCATE(aeolus_errstat)
  DEALLOCATE(aeolus_sat)
  DEALLOCATE(aeolus_auxmet)

  IF (lhook) CALL Dr_Hook('AEOLUS',1,zhook_handle)

<<<<<<< HEAD


END SUBROUTINE Aeolus


=======
END SUBROUTINE Aeolus

>>>>>>> mf-CY46T1_bf.02
!**************************************************************************************************
! Subroutine/Function | Synop_1
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/05/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307080, 081, 086, 090, 083, 082
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_1(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(2,2)                :: jump
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  LOGICAL                                          :: l_ship,l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_1',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0     = kobs
    iw0       = kw
    l_ship    = .FALSE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    jump(1,1) = (NINT(values(j*kel+tconfig%iindice(031001)))-1) * tconfig%ioffset(1)
    jump(1,2) = jump(1,1)
    IF (tconfig%icheck(1) /= -1) THEN
      jump(2,1) = (NINT(values(j*kel+tconfig%icheck(1)+jump(1,2)))-1) * tconfig%ioffset(2)
    ENDIF
    jump(2,2) = jump(1,2) + jump(2,1)
    iter_rr   = tconfig%icheck(2)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,jump(2,2),0,jump(2,2),0,jump(2,2),iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_1',1,zhook_handle)

END SUBROUTINE Synop_1

!**************************************************************************************************
! Subroutine/Function | Synop_2
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/05/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 308009
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_2(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(1,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_2',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0  = kobs
    iw0    = kw
    l_ship = .TRUE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    jump(1,1) = (NINT(values(j*kel+tconfig%iindice(031001)))-1) * tconfig%ioffset(1)
    jump(1,2) = jump(1,1)
    iter_rr   = tconfig%icheck(1)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,0,jump(1,2),jump(1,2),0,jump(1,2),iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_2',1,zhook_handle)

END SUBROUTINE Synop_2

!**************************************************************************************************
! Subroutine/Function | Synop_3
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/05/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307084
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_3(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(3,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_3',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0  = kobs
    iw0    = kw
    l_ship = .FALSE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    jump(1,1) = (NINT(values(j*kel+tconfig%iindice(031001)))-1) * tconfig%ioffset(1)
    jump(1,2) = jump(1,1)
    jump(2,1) = (NINT(values(j*kel+tconfig%icheck(1)+jump(1,2)))-1) * tconfig%ioffset(2)
    jump(2,2) = jump(1,2) + jump(2,1)
    jump(3,1) = (NINT(values(j*kel+tconfig%icheck(2)+jump(2,2)))-1) * tconfig%ioffset(3)
    jump(3,2) = jump(2,2) + jump(3,1)
    iter_rr   = tconfig%icheck(3)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,jump(2,2),0,jump(3,2),0,jump(3,2),iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_3',1,zhook_handle)

END SUBROUTINE Synop_3

!**************************************************************************************************
! Subroutine/Function | Synop_4
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/05/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307079
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_4(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(7,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_4',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0  = kobs
    iw0    = kw
    l_ship = .FALSE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    jump(1,1) = (NINT(values(j*kel+tconfig%iindice(031001)))-1) * tconfig%ioffset(1)
    jump(1,2) = jump(1,1)
    jump(2,1) = (NINT(values(j*kel+tconfig%icheck(1)+jump(1,2)))-1) * tconfig%ioffset(2)
    jump(2,2) = jump(1,2) + jump(2,1)
    jump(3,1) = (NINT(values(j*kel+tconfig%icheck(2)+jump(2,2)))-1) * tconfig%ioffset(3)
    jump(3,2) = jump(2,2) + jump(3,1)
    jump(4,1) = (NINT(values(j*kel+tconfig%icheck(3)+jump(3,2)))-1) * tconfig%ioffset(4)
    jump(4,2) = jump(3,2) + jump(4,1)
    jump(5,1) = (NINT(values(j*kel+tconfig%icheck(4)+jump(4,2)))-1) * tconfig%ioffset(5)
    jump(5,2) = jump(4,2) + jump(5,1)
    jump(6,1) = (NINT(values(j*kel+tconfig%icheck(5)+jump(5,2)))-1) * tconfig%ioffset(6)
    IF (NINT(values(j*kel+tconfig%icheck(5)+jump(5,2))) /= 0) tconfig%iindice(022043) = tconfig%icheck(8)
    jump(6,2) = jump(5,2) + jump(6,1)
    jump(7,1) = (NINT(values(j*kel+tconfig%icheck(6)+jump(6,2)))-1) * tconfig%ioffset(7)
    jump(7,2) = jump(6,2) + jump(7,1)
    iter_rr   = tconfig%icheck(7)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,jump(4,2),jump(6,2),jump(7,2),0,jump(7,2),iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF
! reinit de certaines valeurs dans tconfig (pas beau... mais)
    tconfig%iindice(022043) = -1

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_4',1,zhook_handle)

END SUBROUTINE Synop_4

!**************************************************************************************************
! Subroutine/Function | Synop_5
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/05/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307096
!--------------------------------------------------------------------------------------------------
! History :  12/02/2014 F. Guillaume : bugfix adressage des descripteurs
!**************************************************************************************************
SUBROUTINE Synop_5(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(14,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_5',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0     = kobs
    iw0       = kw
    l_ship    = .FALSE.
    l_radome  = .TRUE.
    jump(:,:) = 0

! - calcul des sauts
    jump(1,1)  = (NINT(values(j*kel+tconfig%iindice(031001)))-1) * tconfig%ioffset(1)
    jump(1,2)  = jump(1,1)
    jump(2,1)  = (NINT(values(j*kel+tconfig%icheck(1)+jump(1,2)))-1) * tconfig%ioffset(2)
    jump(2,2)  = jump(1,2) + jump(2,1)
    jump(3,1)  = (NINT(values(j*kel+tconfig%icheck(2)+jump(2,2)))-1) * tconfig%ioffset(3)
    IF (NINT(values(j*kel+tconfig%icheck(2)+jump(2,2))) /= 0) tconfig%iindice(022043) = tconfig%icheck(15)
    jump(3,2)  = jump(2,2) + jump(3,1)
    jump(4,1)  = (NINT(values(j*kel+tconfig%icheck(3)+jump(3,2)))-1) * tconfig%ioffset(4)
    IF (NINT(values(j*kel+tconfig%icheck(3)+jump(3,2))) /= 0) tconfig%iindice(013013) = tconfig%icheck(16)
    jump(4,2)  = jump(3,2) + jump(4,1)
    jump(5,1)  = (NINT(values(j*kel+tconfig%icheck(4)+jump(4,2)))-1) * tconfig%ioffset(5)
    IF (NINT(values(j*kel+tconfig%icheck(4)+jump(4,2))) /= 0) tconfig%iindice(020010) = tconfig%icheck(17)
    jump(5,2)  = jump(4,2) + jump(5,1)
    jump(6,1)  = (NINT(values(j*kel+tconfig%icheck(5)+jump(5,2)))-1) * tconfig%ioffset(6)
    jump(6,2)  = jump(5,2) + jump(6,1)
    jump(7,1)  = (NINT(values(j*kel+tconfig%icheck(6)+jump(6,2)))-1) * tconfig%ioffset(7)
    jump(7,2)  = jump(6,2) + jump(7,1)
    jump(8,1)  = (NINT(values(j*kel+tconfig%icheck(7)+jump(7,2)))-1) * tconfig%ioffset(8)
    jump(8,2)  = jump(7,2) + jump(8,1)
    jump(9,1)  = (NINT(values(j*kel+tconfig%icheck(8)+jump(8,2)))-1) * tconfig%ioffset(9)
    jump(9,2)  = jump(8,2) + jump(9,1)
    jump(10,1) = (NINT(values(j*kel+tconfig%icheck(9)+jump(9,2)))-1) * tconfig%ioffset(10)
    jump(10,2) = jump(9,2) + jump(10,1)
    jump(11,1) = (NINT(values(j*kel+tconfig%icheck(10)+jump(10,2)))-1) * tconfig%ioffset(11)
    jump(11,2) = jump(10,2) + jump(11,1)
    jump(12,1) = (NINT(values(j*kel+tconfig%icheck(11)+jump(11,2)))-1) * tconfig%ioffset(12)
    jump(12,2) = jump(11,2) + jump(12,1)
    jump(13,1) = (NINT(values(j*kel+tconfig%icheck(12)+jump(12,2)))-1) * tconfig%ioffset(13)
    jump(13,2) = jump(12,2) + jump(13,1)
    jump(14,1) = (NINT(values(j*kel+tconfig%icheck(13)+jump(13,2)))-1) * tconfig%ioffset(14)
    jump(14,2) = jump(13,2) + jump(14,1)
    IF (NINT(values(j*kel+tconfig%icheck(13)+jump(13,2))) /= 0) THEN
      tconfig%iindice(013011) = tconfig%icheck(18)
      tconfig%iindice(004024) = tconfig%icheck(19)
      tconfig%icheck(14)     = 5
    ENDIF
    iter_rr    = tconfig%icheck(14)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,jump(3,2),jump(2,2),jump(13,2),jump(4,2),jump(13,2),iter_rr,l_ship,l_radome,TabSlots)

! reinit de certaines valeurs dans tconfig (pas beau... mais)
    tconfig%iindice(022043) = -1
    tconfig%iindice(013013) = -1
    tconfig%iindice(020010) = -1
    tconfig%iindice(013011) = -1
    tconfig%iindice(004024) = -1
    tconfig%icheck(14)      = -1

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_5',1,zhook_handle)

END SUBROUTINE Synop_5

!**************************************************************************************************
! Subroutine/Function | Synop_6
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/05/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307091
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_6(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(9,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_6',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0  = kobs
    iw0    = kw
    l_ship = .FALSE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    jump(1,1) = (NINT(values(j*kel+tconfig%iindice(031000)))-1) * tconfig%ioffset(1)
    jump(1,2) = jump(1,1)
    jump(2,1) = (NINT(values(j*kel+tconfig%icheck(1)+jump(1,2)))-1) * tconfig%ioffset(2)
    jump(2,2) = jump(1,2) + jump(2,1)
    jump(3,1) = (NINT(values(j*kel+tconfig%icheck(2)+jump(2,2)))-1) * tconfig%ioffset(3)
    jump(3,2) = jump(2,2) + jump(3,1)
    IF (NINT(values(j*kel+tconfig%icheck(2)+jump(2,2))) /= 0) tconfig%iindice(022043) = tconfig%icheck(10)
    jump(4,1) = (NINT(values(j*kel+tconfig%icheck(3)+jump(3,2)))-1) * tconfig%ioffset(4)
    jump(4,2) = jump(3,2) + jump(4,1)
    IF (NINT(values(j*kel+tconfig%icheck(3)+jump(3,2))) /= 0) tconfig%iindice(013013) = tconfig%icheck(11)
    jump(5,1) = (NINT(values(j*kel+tconfig%icheck(4)+jump(4,2)))-1) * tconfig%ioffset(5)
    jump(5,2) = jump(4,2) + jump(5,1)
    IF (NINT(values(j*kel+tconfig%icheck(4)+jump(4,2))) /= 0) tconfig%iindice(020010) = tconfig%icheck(12)
    jump(6,1) = (NINT(values(j*kel+tconfig%icheck(5)+jump(5,2)))-1) * tconfig%ioffset(6)
    jump(6,2) = jump(5,2) + jump(6,1)
    jump(7,1) = (NINT(values(j*kel+tconfig%icheck(6)+jump(6,2)))-1) * tconfig%ioffset(7)
    jump(7,2) = jump(6,2) + jump(7,1)
    jump(8,1) = (NINT(values(j*kel+tconfig%icheck(7)+jump(7,2)))-1) * tconfig%ioffset(8)
    jump(8,2) = jump(7,2) + jump(8,1)
    jump(9,1) = (NINT(values(j*kel+tconfig%icheck(8)+jump(8,2)))-1) * tconfig%ioffset(9)
    jump(9,2) = jump(8,2) + jump(9,1)
    IF (NINT(values(j*kel+tconfig%icheck(8)+jump(8,2))) /= 0) THEN
      tconfig%iindice(013011) = tconfig%icheck(13)
      tconfig%iindice(004024) = tconfig%icheck(14)
      tconfig%icheck(9)       = 1
    ENDIF
    iter_rr   = tconfig%icheck(9)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,jump(3,2),jump(2,2),jump(8,2),jump(4,2),jump(8,2),iter_rr,l_ship,l_radome,TabSlots)

! reinit de certaines valeurs dans tconfig (pas beau... mais)
    tconfig%iindice(022043) = -1
    tconfig%iindice(013013) = -1
    tconfig%iindice(020010) = -1
    tconfig%iindice(013011) = -1
    tconfig%iindice(004024) = -1
    tconfig%icheck(9)       = -1

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_6',1,zhook_handle)

END SUBROUTINE Synop_6

!**************************************************************************************************
! Subroutine/Function | Synop_7
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/08/2011
!--------------------------------------------------------------------------------------------------
! Description : for synop template 308004
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_7(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(1,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_7',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0  = kobs
    iw0    = kw
    l_ship = .TRUE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    iter_rr   = tconfig%icheck(1)

! - remapage des descripteurs
    tconfig%iindice(005001) = tconfig%iindice(005002)
    tconfig%iindice(006001) = tconfig%iindice(006002)
    tconfig%iindice(012101) = tconfig%iindice(012004)
    tconfig%iindice(012103) = tconfig%iindice(012006)
    tconfig%iindice(022043) = tconfig%iindice(022042)
    tconfig%iindice(011001) = tconfig%iindice(011011)
    tconfig%iindice(011002) = tconfig%iindice(011012)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,0,0,0,0,0,iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_7',1,zhook_handle)

END SUBROUTINE Synop_7

!**************************************************************************************************
! Subroutine/Function | Synop
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/07/2010
!--------------------------------------------------------------------------------------------------
! Description : common decoding process for synop data
!--------------------------------------------------------------------------------------------------
! History :
!           29/01/2014 suppression du code pays dans le statid (stocke dans i_pays_orig)
!           30/01/2014 cas des plateformes sur liste (heritage oulan) + codetype radome
!           08/04/2015 traitement particulier des radomes francais
!           18/02/2016 traitement des \0 eventuels dans les statid
!           08/07/2016 changement dans l'ordre des RR + supression du seuil 500m pour Pmer
!**************************************************************************************************
SUBROUTINE Synop(kobs,kw,kel,tconfig,iterr,j,jump1,jump2,jump3,jump4,jump5,iter_rr,l_ship,l_radome,TabSlots)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel,j,iter_rr
  INTEGER(kind=jpim), INTENT(IN)                   :: jump1,jump2,jump3,jump4,jump5
  LOGICAL, INTENT(INOUT)                           :: l_ship, l_radome
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: i_Prescd, i_valid, Nebul, i, ichar0
  INTEGER(KIND=jpim)                               :: i_indic_omm, i_pays_orig, inddate, i_TypeSta, i_ammend, i_cod
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  REAL(KIND=jprd),DIMENSION(5,2)                   :: t_rr
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, valt, pmer, pres, Hu, dd, ff, snow
  REAL(KIND=jprd)                                  :: zdelta, zes, zesop, zqs, zq, zqeefh,tmer
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident
  CHARACTER(len=80)                                :: chaine
  LOGICAL                                          :: l_synor
  INTEGER(kind=jpim), DIMENSION(20)                :: PlatformList    ! a deplacer en variable 'module'
  INTEGER(kind=jpim), DIMENSION(5)                 :: FrenchStates
<<<<<<< HEAD
#include "fcttrmd.func.h"
=======
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('SYNOP',0,zhook_handle)

  i_valid            = 0
  PlatformList(:)    = -1
!  Origine(:) = -1
  PlatformList(1:12) = (/1300,1400,1401,2517,6252,6254,6320,6321,10004,10007,10015,10124/)
  FrenchStates(1:5)  = (/118,306,412,504,614/)
!  Origine(1:8) = (/80,81,89,180,181,202,212,242/)
  l_synor            = .FALSE.
  kobs               = kobs + 1

! --- recuperation identifiant
  i_indic_omm = 0
  i_pays_orig = 0
  s_ident = ""
  IF (tconfig%iindice(001001) /= -1) THEN
    IF (values(j*kel+tconfig%iindice(001001))/=rabsi .AND. values(j*kel+tconfig%iindice(001002))/=rabsi &
       & .AND. values(j*kel+tconfig%iindice(001001))/= 0._jprd) THEN
      i_indic_omm = NINT(values(j*kel+tconfig%iindice(001001)))*1000+NINT(values(j*kel+tconfig%iindice(001002)))
      IF (tconfig%iindice(001101) /= -1) i_pays_orig  = NINT(values(j*kel+tconfig%iindice(001101)))
      WRITE(clsid(kobs),'(3x,i5.5)') i_Indic_Omm
    ELSEIF (values(j*kel+tconfig%iindice(001101))/=rabsi .AND. values(j*kel+tconfig%iindice(001102))/=rabsi) THEN
      i_pays_orig  = NINT(values(j*kel+tconfig%iindice(001101)))
      i_indic_omm = NINT(values(j*kel+tconfig%iindice(001102)))
      WRITE(clsid(kobs),'(i8.8)') i_Indic_Omm
    ELSE
      iterr(12) = iterr(12) + 1
      i_valid = 1
    ENDIF
  ELSEIF (tconfig%iindice(001011) /= -1) THEN
    IF (values(j*kel+tconfig%iindice(001011)) /= rabsi) THEN
      s_ident = cvals(NINT(values(j*kel+tconfig%iindice(001011)))/1000)(1:8)
      ichar0  = index(s_ident,ACHAR(0))
      if (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
      clsid(kobs)(1:8)  = ADJUSTL(s_ident)
    ELSE
      iterr(12) = iterr(12) + 1
      i_valid = 1
    ENDIF
  ENDIF

!FGFG probleme des radome et synor
  IF (l_radome) THEN
    IF (ksec1(7) == 50) THEN
      l_synor = .TRUE.
      l_radome = .FALSE.
    ELSE
      SELECT CASE (LPacome)
      CASE (.TRUE.)
        IF (ANY(FrenchStates(:) .EQ. i_pays_orig) .AND. .NOT.ANY(Origine(:) .EQ. ksec1(7))) THEN
          i_valid   = 1
          iterr(15) = iterr(15) + 1
        ENDIF
      CASE (.FALSE.)
        IF (ANY(FrenchStates(:) .EQ. i_pays_orig)) THEN
          i_valid   = 1
          iterr(14) = iterr(14) + 1
        ENDIF
      END SELECT
    ENDIF
  ENDIF

!FGFG probleme des plateformes
  if (tconfig%iindice(001015) /= -1) then
    chaine = cvals(nint(values(j*kel+tconfig%iindice(001015)))/1000)(1:80)
    if (index(chaine,'Platform') > 0 .OR. index(chaine,'platform') > 0 .OR. index(chaine,'PLATFORM') > 0) then
      l_ship = .TRUE.
    endif
  endif
  if (ANY(PlatformList(:) .EQ. i_indic_omm)) THEN
    l_ship = .TRUE.
  endif
!FGFG

! --- controle lat/lon
  IF (tconfig%iindice(005001) /= -1) THEN
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
  ELSE
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
  ENDIF
  IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
    iterr(5) = iterr(5) + 1
    i_valid = 1
  ENDIF

! --- recuperation et controle de la date
  t_date(:) = 0._jprd
  inddate = tconfig%iindice(004001)
  t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
  IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
    iterr(3) = iterr(3) + 1
    i_valid = 1
  ENDIF

  IF (i_valid == 0) THEN

! --- recuperation du type de station
    i_TypeSta = 3
    i_cod = NSRSCD
    IF (values(j*kel+tconfig%iindice(002001)) /= rabsi) THEN
      i_TypeSta = NINT(values(j*kel+tconfig%iindice(002001)))
      IF (i_TypeSta == 0) i_cod = NATSCD
    ENDIF
    IF (l_synor) i_cod  = NSYRCD
    IF (l_radome) i_cod = NRADOH
    IF (l_ship) i_cod   = i_cod + 10
    IF (Ksec1(7) == 170) i_cod = NBLSCD
    IF (Ksec1(7) == 172) i_cod = NBLSCD
    IF (Ksec1(7) == 176) i_cod = NBLSCD
    IF (Ksec1(7) == 178) i_cod = NBLSCD
    IF (Ksec1(7) == 180) i_cod = NBSSCD
! --- recuperation de l'altitude (baro en priorite)
    valt = rabso
    IF (tconfig%iindice(007030) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(007030)) /= rabsi) THEN
        valt = values(j*kel+tconfig%iindice(007030))
      ENDIF
    ENDIF
    IF (tconfig%iindice(007031) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(007031)) /= rabsi) THEN
        valt = values(j*kel+tconfig%iindice(007031))
      ENDIF
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    zent(kobs,NCIOTP) = NSYNOP
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = 1000 * i_TypeSta + i_cod
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIALT) = valt
    zent(kobs,NCIRLN) = 1              ! bufrtype de type solomm
    zentsup(kobs,1)   = i_pays_orig

! --- recuperation et controle de la pression et de la pmer
    Pres = rabso
    Pmer = rabso
    i_Prescd = 5
    IF (tconfig%iindice(010051) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(010051)) /= rabsi .AND. NINT(values(j*kel+tconfig%iindice(010051))) /= 0) THEN
        Pmer = values(j*kel+tconfig%iindice(010051))
      ELSE
        iterr(10) = iterr(10) + 1
      ENDIF
    ENDIF
    IF (tconfig%iindice(010004) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(010004)) /= rabsi .AND. NINT(values(j*kel+tconfig%iindice(010004))) /= 0) THEN
        Pres = values(j*kel+tconfig%iindice(010004))
      ELSE
        iterr(13) = iterr(13) + 1
      ENDIF
    ENDIF
    IF (tconfig%iindice(007004) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(007004)) /= rabsi .AND. i_Prescd == 5) THEN
        SELECT CASE (NINT(values(j*kel+tconfig%iindice(007004))))
        CASE (85000)
          i_Prescd = 2
        CASE (70000)
          i_Prescd = 3
        CASE (90000)
          i_Prescd = 9
        CASE (100000)
          i_Prescd = 10
        CASE (50000)
          i_Prescd = 11
        CASE (92500)
          i_Prescd = 12
        END SELECT
      ENDIF
    ENDIF

    SELECT CASE (l_ship)
    CASE (.TRUE.)
      IF (Pmer /= rabso) THEN
        i_Prescd = 0
        kw = kw + 1
<<<<<<< HEAD
        zwagon(kw,1) = Varno%Ps
        zwagon(kw,2) = 0.0
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Pmer
        zwagon(kw,5) = 2048
        kw = kw + 1
=======
>>>>>>> mf-CY46T1_bf.02
        zwagon(kw,1) = Varno%z
        zwagon(kw,2) = -Pmer
        zwagon(kw,3) = rabso
        zwagon(kw,4) = 0
        zwagon(kw,5) = 2048
      ENDIF
    CASE (.FALSE.)
      IF (valt /= rabso .AND. Pres /= rabso .AND. SynopPsMethod /= 'MSL') THEN
        i_Prescd = 1
        kw = kw + 1
        zwagon(kw,1) = Varno%Ps
        zwagon(kw,2) = valt * RG
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Pres
        zwagon(kw,5) = 2048
        kw = kw + 1
        zwagon(kw,1) = Varno%z
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = valt * RG
        zwagon(kw,5) = 2048
      ELSE IF (valt /= rabso .AND. Pmer /= rabso .AND. SynopPsMethod /= 'SFC') THEN
        i_Prescd = 0
        kw = kw + 1
        zwagon(kw,1) = Varno%Ps
        zwagon(kw,2) = 0.0
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Pmer
        zwagon(kw,5) = 2048
        kw = kw + 1
        zwagon(kw,1) = Varno%z
        zwagon(kw,2) = -Pmer
        zwagon(kw,3) = rabso
        zwagon(kw,4) = 0
        zwagon(kw,5) = 2048
      ELSE IF (values(j*kel+tconfig%iindice(007004)) /=rabsi .AND. &
             & values(j*kel+tconfig%iindice(010009)) /=rabsi .AND. &
             & SynopPsMethod == 'ANY' .AND. &
             & valt /= rabso) THEN
        kw = kw + 1
        zwagon(kw,1) = Varno%z
        zwagon(kw,2) = values(j*kel+tconfig%iindice(007004))
        zwagon(kw,3) = rabso
        zwagon(kw,4) = values(j*kel+tconfig%iindice(010009)) * RG
        zwagon(kw,5) = 2048
      ENDIF
    END SELECT

    zent(kobs,NCISTD) = i_ammend + i_Prescd*100000       ! numero d'amendement

! --- recuperation de la Pmer (-> fcqodb)
    IF (Pmer /= rabso .AND. valt /= rabso) THEN
      kw = kw + 1
      zwagon(kw,1) = Varno%pmsl
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Pmer
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012101))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012101))
      kw = kw + 1
      zwagon(kw,1) = Varno%t2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(012103))/=rabsi) THEN
      Td  = values(j*kel+tconfig%iindice(012103))
    ENDIF

! --- calcul de l'humidite a 2m
    Hu = nabso
<<<<<<< HEAD
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
=======
    IF ( T2m /= rabso .AND. Td /= rabso .AND. Td <= T2m) THEN
>>>>>>> mf-CY46T1_bf.02
      Hu = NINT(100._jprd * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = Varno%rh2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = 2048
! --- calcul de l'humidite specifique
      IF ( Pres /= rabso) THEN
        zdelta = MAX(0._jprd,SIGN(1._jprd,RTT - T2m)) ! O=eau  1= glace
        zes    = FOEW(T2m,zdelta)
        zesop  = zes / Pres
        zqs    = FOQS(zesop)
        zq     = FOQS(Hu/100._jprd*zesop)
        zqeefh = zqs * 0.10_jprd
        kw = kw + 1
        zwagon(kw,1) = Varno%q
        zwagon(kw,2) = Pres
        zwagon(kw,3) = zqeefh
        zwagon(kw,4) = zq
        zwagon(kw,5) = 2048
      ENDIF
    ENDIF

! --- recuperation et controle de nebulosite totale
    IF (tconfig%iindice(020010) /= -1) THEN
      Nebul = nabso
      IF (values(j*kel+tconfig%iindice(020010)+jump4) /=rabsi) THEN
        Nebul = NINT(values(j*kel+tconfig%iindice(020010)+jump4))
        kw = kw + 1
        zwagon(kw,1) = Varno%n
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Nebul
        zwagon(kw,5) = 2048
      ENDIF
    ENDIF

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011001)+jump3) /= rabsi .AND. values(j*kel+tconfig%iindice(011002)+jump3) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001)+jump3)
      ff = values(j*kel+tconfig%iindice(011002)+jump3)
      kw = kw + 1
      zwagon(kw,1) = Varno%u10m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = 2048
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

! --- recuperation et controle de la couche de neige
    IF (tconfig%iindice(013013) /= -1) THEN
      snow = rabso
      IF (values(j*kel+tconfig%iindice(013013)+jump1) /= rabsi) THEN
        snow = values(j*kel+tconfig%iindice(013013)+jump1)
        kw = kw + 1
        zwagon(kw,1) = Varno%sfall
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = snow
        zwagon(kw,5) = 2048
      ENDIF
    ENDIF

! --- recuperation et controle de Tmer
    IF (tconfig%iindice(022043) /= -1) THEN
      tmer = rabso
      IF (values(j*kel+tconfig%iindice(022043)+jump2) /= rabsi) THEN
        tmer = values(j*kel+tconfig%iindice(022043)+jump2)
        kw = kw + 1
        zwagon(kw,1) = Varno%ts
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = tmer
        zwagon(kw,5) = 2048
      ENDIF
    ENDIF

! --- recuperation et controle des precipitations (6 12 3 24 hh)
    t_rr(:,:) = rabsi
    IF (tconfig%iindice(013023) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(013023)) /= rabsi .AND. values(j*kel+tconfig%iindice(013023)) /= -0.1_jprd) THEN
        t_rr(4,2) = 86400.
        t_rr(4,1) = values(j*kel+tconfig%iindice(013023))
      ENDIF
    ENDIF
    DO i=0,(iter_rr-1)
      IF (values(j*kel+tconfig%iindice(004024)+jump5+i*2) /= rabsi .and. &
        & values(j*kel+tconfig%iindice(013011)+jump5+i*2) /= -0.1_jprd) THEN
        SELECT CASE (NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2)))
        CASE (-6)
          t_rr(1,2) = 21600.
          t_rr(1,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-12)
          t_rr(2,2) = 43200.
          t_rr(2,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-3)
          t_rr(3,2) = 10800.
          t_rr(3,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-24)
          t_rr(4,2) = 86400.
          t_rr(4,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-60)
          t_rr(5,2) = ABS(NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2)))*60.
          t_rr(5,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (0)
          iterr(11) = iterr(11) + 1
          print *, "incorrect Time period for RR rejected : ",clsid(kobs)(1:8), &
                 & NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2))
        CASE DEFAULT
          t_rr(5,2) = ABS(NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2)))*3600.
          t_rr(5,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        END SELECT
      ENDIF
    ENDDO
    DO i=1,5
      IF (t_rr(i,1) /= rabsi) THEN
        kw = kw + 1
        zwagon(kw,1) = Varno%rr
        zwagon(kw,2) = Pres
        zwagon(kw,3) = t_rr(i,2)
        zwagon(kw,4) = t_rr(i,1)
        zwagon(kw,5) = 2048
        EXIT
      ENDIF
    ENDDO
  ENDIF

  IF (lhook) CALL Dr_Hook('SYNOP',1,zhook_handle)

END SUBROUTINE Synop

!**************************************************************************************************
! Subroutine/Function | Modes
! Source Filename     | bator_decodbufr_mod.F90
! Author              | V. Pourret (CNRM/GMAP/OBS)
! Creation Date       | 17/02/2018
!--------------------------------------------------------------------------------------------------
! Description : modes data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Modes(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i,jj
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
<<<<<<< HEAD
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_trans_system
  INTEGER(KIND=jpim)                               :: i_ammend, iden_len, iflag, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, pres, dd, ff
=======
  REAL(KIND=jprb),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_trans_system
  INTEGER(KIND=jpim)                               :: i_ammend, iden_len, iflag, ichar0
  REAL(KIND=jprb)                                  :: vlat, vlon, T2m, pres, dd, ff
>>>>>>> mf-CY46T1_bf.02
  REAL(KIND=jprb)                                  :: zhook_handle
  CHARACTER(LEN=8)                                 :: s_ident
!  print *," lecture BUFR MODES" 

  IF (lhook) CALL Dr_Hook('MODES',0,zhook_handle)

  iobs0 = kobs
  iw0   = kw

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF
!    print *,vlon,vlat," lon lat" 

! --- recuperation et controle de la date
<<<<<<< HEAD
    t_date(:) = 0._jprd
=======
    t_date(:) = 0._jprb
>>>>>>> mf-CY46T1_bf.02
    inddate = tconfig%iindice(004001)
    !--- les valeurs sont séparées par des champs associated fields
    DO jj=1,6
    t_date(jj) = values(j*kel+inddate+tconfig%ioffset(1)*(jj-1))
    ENDDO
<<<<<<< HEAD
    IF (values(j*kel+inddate+10) == RABSI) t_date(6) = 0._jprd
=======
    IF (values(j*kel+inddate+10) == RABSI) t_date(6) = 0._jprb
>>>>>>> mf-CY46T1_bf.02
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF
!    print *,t_date(:)," date" 

! --- recuperation et controle de la pression ou de l'altitude
    pres = rabso
    IF (values(j*kel+tconfig%iindice(007010)) /= rabsi) THEN
    pres = values(j*kel+tconfig%iindice(007010))
    iflag = 4111
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation phase de vol
    i_phase_vol = 7
    IF (values(j*kel+tconfig%iindice(008009)) /= rabsi) THEN
      SELECT CASE (NINT(values(j*kel+tconfig%iindice(008009))))
      CASE (2:6)
        i_phase_vol = NINT(values(j*kel+tconfig%iindice(008009)))
      END SELECT
    ENDIF

! --- recuperation systeme de retransmission
    i_trans_system = 7

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001008) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001008))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001008)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF
    !print *, "1008 : ",values(j*kel+tconfig%iindice(001008)),s_ident

    IF (LEN(TRIM(s_ident)) == 0) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001006))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF
    !print *, "1006 : ",values(j*kel+tconfig%iindice(001006)),s_ident

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NAIREP
    zent(kobs,NCIRFL) = 11111
<<<<<<< HEAD
    zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_trans_system + NMDEHS 
=======
    zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_trans_system + NMDEHS
>>>>>>> mf-CY46T1_bf.02
    clsid(kobs)(1:8) = ADJUSTL(s_ident)
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = Varno%u
      zwagon(kw,2) = pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
<<<<<<< HEAD
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
=======
      IF (dd == 0._jprb .AND. ff > 0._jprb) kw = kw - 1
>>>>>>> mf-CY46T1_bf.02
    ENDIF
!    print *,dd,ff,height,"direction, force, hauteur", Varno%u
    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF
 
  ENDDO

  IF (lhook) CALL Dr_Hook('MODES',1,zhook_handle)

END SUBROUTINE Modes

!**************************************************************************************************
! Subroutine/Function | acar
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : acar data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           02/12/2013 F. Guillaume : add seconds to observation date
!           27/05/2015 F. Guillaume : add flight number as statid when identification is missing
!           25/08/2015 F. Guillaume : delete <NULL> characters in s_ident
!**************************************************************************************************
SUBROUTINE Acar(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_trans_system
  INTEGER(KIND=jpim)                               :: i_ammend, iden_len, iflag, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Pres, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident

  IF (lhook) CALL Dr_Hook('ACAR',0,zhook_handle)

  iobs0 = kobs
  iw0   = kw

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:6) = values(j*kel+inddate:j*kel+inddate+5)
    IF (values(j*kel+inddate+5) == RABSI) t_date(6) = 0._jprd
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la pression ou de l'altitude
    Pres = rabso
    IF (values(j*kel+tconfig%iindice(007004)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(007004))
      iflag = 2063
    ELSE IF (values(j*kel+tconfig%iindice(010070)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(010070))
      iflag = 4111
    ELSE IF (values(j*kel+tconfig%iindice(007010)) /= rabsi) THEN
       Pres = values(j*kel+tconfig%iindice(007010))
       iflag = 4111
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation phase de vol
    i_phase_vol = 7
    IF (values(j*kel+tconfig%iindice(008004)) /= rabsi) THEN
      SELECT CASE (NINT(values(j*kel+tconfig%iindice(008004))))
      CASE (2:6)
        i_phase_vol = NINT(values(j*kel+tconfig%iindice(008004)))
      END SELECT
    ENDIF

! --- recuperation systeme de retransmission
    i_trans_system = 7
    IF (values(j*kel+tconfig%iindice(002062)) /= rabsi) THEN
      i_trans_system = NINT(values(j*kel+tconfig%iindice(002062)))
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001008) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001008))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001008)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF
    IF (LEN(TRIM(s_ident)) == 0) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001006))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NAIREP
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_trans_system + NACARS
    clsid(kobs)(1:8) = ADJUSTL(s_ident)
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de T et TD
    T2m = rabso
    IF (values(j*kel+tconfig%iindice(012001))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012001))
      kw = kw + 1
      zwagon(kw,1) = Varno%t
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = Varno%u
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('ACAR',1,zhook_handle)

END SUBROUTINE Acar

!**************************************************************************************************
! Subroutine/Function | amdar
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : amdar data Bufr to bator converter TO BE FINALISED
!--------------------------------------------------------------------------------------------------
! History :
!           02/12/2013 F. Guillaume : add altitude datum in ZENT
!           25/08/2015 F. Guillaume : delete <NULL> characters in s_ident
!**************************************************************************************************
SUBROUTINE amdar(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_navi_system, iden_len, iflag
  INTEGER(KIND=jpim)                               :: i_ammend, Hu, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Pres, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident

  IF (lhook) CALL Dr_Hook('AMDAR',0,zhook_handle)

  iobs0 = kobs
  iw0   = kw

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de l'altitude
    Pres = rabso
    IF (values(j*kel+tconfig%iindice(007002)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(007002))
      iflag = 4096
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation phase de vol
    i_phase_vol = 7
    IF (values(j*kel+tconfig%iindice(008004)) /= rabsi) THEN
      SELECT CASE (NINT(values(j*kel+tconfig%iindice(008004))))
      CASE (2:6)
        i_phase_vol = NINT(values(j*kel+tconfig%iindice(008004)))
      END SELECT
    ENDIF

! --- recuperation systeme de navigation
    i_navi_system = 7
    IF (values(j*kel+tconfig%iindice(002061)) /= rabsi) THEN
      i_navi_system = NINT(values(j*kel+tconfig%iindice(002061)))
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001006) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001006))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000)(1:MIN(iden_len,8))
    ENDIF
    ichar0 = index(s_ident,ACHAR(0))
    IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NAIREP
    zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + NAMDAR
    zent(kobs,NCIRFL) = 11111
    clsid(kobs)(1:8) = ADJUSTL(s_ident)
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIALT) = Pres
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012192))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012192))
      kw = kw + 1
      zwagon(kw,1) = Varno%t
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF
    IF (values(j*kel+tconfig%iindice(012194))/=rabsi) THEN
      Td  = values(j*kel+tconfig%iindice(012194))
    ENDIF

! --- calcul de l'humidite relative
    Hu = nabso
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
      Hu = NINT(100. * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = Varno%rh
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = Varno%u
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('AMDAR',1,zhook_handle)

END SUBROUTINE amdar

!**************************************************************************************************
! Subroutine/Function | airep
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : airep data Bufr to bator converter TO BE FINALISED
!--------------------------------------------------------------------------------------------------
! History :
!           02/12/2013 F. Guillaume : add altitude datum in ZENT
!           25/08/2015 F. Guillaume : delete <NULL> characters in s_ident
!**************************************************************************************************
SUBROUTINE airep(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_navi_system, iden_len, iflag
  INTEGER(KIND=jpim)                               :: i_ammend, Hu, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Pres, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident

  IF (lhook) CALL Dr_Hook('AIREP',0,zhook_handle)

  iobs0 = kobs
  iw0   = kw

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de l'altitude
    Pres = rabso
    IF (values(j*kel+tconfig%iindice(007002)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(007002))
      iflag = 4096
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation phase de vol
    i_phase_vol = 7
    IF (values(j*kel+tconfig%iindice(008004)) /= rabsi) THEN
      SELECT CASE (NINT(values(j*kel+tconfig%iindice(008004))))
      CASE (2:6)
        i_phase_vol = NINT(values(j*kel+tconfig%iindice(008004)))
      END SELECT
    ENDIF

! --- recuperation systeme de navigation
    i_navi_system = 7
    IF (values(j*kel+tconfig%iindice(002061)) /= rabsi) THEN
      i_navi_system = NINT(values(j*kel+tconfig%iindice(002061)))
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001006) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001006))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000)(1:MIN(iden_len,8))
    ENDIF
    ichar0 = index(s_ident,ACHAR(0))
    IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NAIREP
    zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + NAIRCD
    zent(kobs,NCIRFL) = 11111
    clsid(kobs)(1:8) = ADJUSTL(s_ident)
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIALT) = Pres
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012192))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012192))
      kw = kw + 1
      zwagon(kw,1) = Varno%t
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF
    IF (values(j*kel+tconfig%iindice(012194))/=rabsi) THEN
      Td  = values(j*kel+tconfig%iindice(012194))
    ENDIF

! --- calcul de l'humidite relative
    Hu = nabso
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
      Hu = NINT(100. * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = Varno%rh
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = Varno%u
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('AIREP',1,zhook_handle)

END SUBROUTINE airep

!**************************************************************************************************
! Subroutine/Function | gpssol
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : gpssol data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE gpssol(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i,k
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate, deltacenter
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: Period
  INTEGER(KIND=jpim)                               :: i_ammend,iden_len,pos_tiret
  REAL(KIND=jprd)                                  :: vlat, vlon, valt, retard
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident
  CHARACTER(LEN=20)                                :: s_nom_brut
  TYPE(TDate)                                      :: GpssolDate

  IF (lhook) CALL Dr_Hook('GPSSOL',0,zhook_handle)

  iobs0 = kobs

! - boucle sur les subsets
  subset : DO j=0, ksup(6)-1

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de l'altitude
    Valt = rabso
    IF (values(j*kel+tconfig%iindice(007001)) /= rabsi) THEN
      Valt = values(j*kel+tconfig%iindice(007001))
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (values(j*kel+tconfig%iindice(001015)) /= rabsi) THEN
      s_nom_brut = ADJUSTL(CVALS(NINT(values(j*kel+tconfig%iindice(001015)))/1000))
      iden_len = LEN_TRIM(s_nom_brut)
      Pos_tiret = INDEX(s_nom_brut,"-")
      IF (iden_len <= 9 .AND. Pos_tiret > 1) THEN
        s_ident(1:Pos_tiret-1) = s_nom_brut(1:pos_tiret-1)
        s_ident(Pos_tiret:MIN(iden_len,8)) = s_nom_brut(Pos_tiret+1:iden_len)
      ELSE
        s_ident(1:8) = s_nom_brut(1:8)
      ENDIF
    ELSE
      iterr(13) = iterr(13) + 1
      CYCLE
    ENDIF

! --- controle de time significance
    IF (values(j*kel+tconfig%iindice(008021)) == rabsi .OR. NINT(values(j*kel+tconfig%iindice(008021))) /= 23) THEN
      iterr(11) = iterr(11) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la periode
    IF (values(j*kel+tconfig%iindice(004025)) == rabsi) THEN
      iterr(12) = iterr(12) + 1
      CYCLE
    ENDIF
    Period = NINT(values(j*kel+tconfig%iindice(004025)))
    IF (Period < 5 .AND. Period > 60) THEN
      iterr(12) = iterr(12) + 1
      CYCLE
    ENDIF

! --- controle de l'elevation
    IF (values(j*kel+tconfig%iindice(007021)) == rabsi .OR. NINT(values(j*kel+tconfig%iindice(007021))) /= 90) THEN
      iterr(14) = iterr(14) + 1
      CYCLE
    ENDIF

! --- recuperation du retard de propagation
    retard = values(j*kel+tconfig%iindice(015031))

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NSYNOP
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = 1003*1000+NPGPS                ! version blacklist�e
    clsid(kobs)(1:8)  = ADJUSTL(s_ident)
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIALT) = valt
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr
    zent(kobs,NCISTD) = i_ammend

! --- recuperation retard de propagation
    kw = kw + 1
    zwagon(kw,1) = Varno%apdss
    zwagon(kw,2) = Period
    zwagon(kw,3) = values(j*kel+tconfig%iindice(015032))
    zwagon(kw,4) = retard
    IF (values(j*kel+tconfig%iindice(033038)) /= rabsi) THEN
      zwagon(kw,5) = values(j*kel+tconfig%iindice(033038))
    ENDIF
    zent(kobs,NCINLV) = kw - iw0

      IF (.NOT. ANY(GpssolMethod == (/'CENT','MEAN'/))) CYCLE subset
      DO i=1,INbAllowedGpssol
        IF (TS_Gpssol(i)%WhiteList%statid == s_ident) THEN
          IF (ABS(vlat - TS_Gpssol(i)%WhiteList%lat) > 0.1 .OR. ABS(vlon - TS_Gpssol(i)%WhiteList%lon) > 0.1 .OR. &
            & (s_ident(5:8) /= 'ACR_' .AND. ABS(valt - TS_Gpssol(i)%WhiteList%alt) > 0.5) .OR. &
            & (ANY((/'METO','SGN_','SGN1','ASI_'/) == s_ident(5:8)) .AND. ALL((/0,15,30,45/) /= INT(t_date(5)))) .OR. &
            & INT(t_date(5)) == 59 .OR. TS_Gpssol(i)%WhiteList%dt /= period .OR. retard <1.8 .OR. retard > 3.) CYCLE subset

          GpssolDate = NewDate(int(t_date))  ! FGFG
          DO k=0, inbslot-1
            IF (DiffDate(GpssolDate,TabSlots(k+1)) >=0 .AND. DiffDate(GpssolDate,TabSlots(k+2)) < 0) THEN !FGFG
              IF (TS_Gpssol(i)%SlotList(k+1)%IndexKobs == -9) THEN
                iterr(15) = iterr(15) + 1
              ENDIF
              SELECT CASE (GpssolMethod)
              CASE ('CENT')  ! plus pres du centre
                TS_Gpssol(i)%SlotList(k+1)%NbSlotObs  = 1
                deltacenter = ABS(DiffDate(GpssolDate,AddDate(TabSlots(k+1),DiffDate(TabSlots(k+2),TabSlots(k+1))/2_jpib))) !FGFG

                IF (TS_Gpssol(i)%SlotList(k+1)%delta_time > deltacenter) THEN
                  TS_Gpssol(i)%SlotList(k+1)%IndexKobs  = kobs
                  TS_Gpssol(i)%SlotList(k+1)%IndexKw    = kw
                  TS_Gpssol(i)%SlotList(k+1)%delta_time = deltacenter
                  TS_Gpssol(i)%SlotList(k+1)%Sumvalues  = retard
                ENDIF
              CASE ('MEAN')   ! moyenne
                IF (DiffDate(AddDate(TabSlots(k+1),DiffDate(TabSlots(k+2),TabSlots(k+1))/2_jpib),GpssolDate) == 0) THEN
                  TS_Gpssol(i)%SlotList(k+1)%IndexKobs  = kobs
                  TS_Gpssol(i)%SlotList(k+1)%IndexKw    = kw
                ELSE
                  TS_Gpssol(i)%SlotList(k+1)%IndexKobs  = -8
                ENDIF
                TS_Gpssol(i)%SlotList(k+1)%Sumvalues  = TS_Gpssol(i)%SlotList(k+1)%Sumvalues + retard
                TS_Gpssol(i)%SlotList(k+1)%NbSlotObs  = TS_Gpssol(i)%SlotList(k+1)%NbSlotObs + 1
              END SELECT
            ENDIF
          ENDDO
        ENDIF
      ENDDO

  ENDDO subset

  IF (lhook) CALL Dr_Hook('GPSSOL',1,zhook_handle)

END SUBROUTINE gpssol

!**************************************************************************************************
! Subroutine/Function | Post_Gpssol
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 12/10/2011
!--------------------------------------------------------------------------------------------------
! Description : post-processing for gpssol data : remove duplicate observations (only passive)
!--------------------------------------------------------------------------------------------------
! History :
!           17/10/2012 F. Guillaume   : keep real observation's date for 'CENT' method
!**************************************************************************************************
SUBROUTINE Post_Gpssol(kobs,kw,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: i,k
  INTEGER(KIND=jpim),DIMENSION(6)                  :: t_date                                    
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL dr_hook('Post_Gpssol',0,zhook_handle)

  DO i=1, INbAllowedGpssol
    DO k=1,inbslot
      IF (TS_Gpssol(i)%SlotList(k)%NbSlotObs >0) THEN
      
        t_date = ReturnDateArray(AddDate(TabSlots(k),DiffDate(TabSlots(k+1),TabSlots(k))/2_jpib)) !FGFG
      
        IF (TS_Gpssol(i)%SlotList(k)%IndexKobs <0) THEN
           kobs = kobs + 1
           kw   = kw + 1
           zent(kobs,NCIOTP) = 1
           zent(kobs,NCIRFL) = 11111
           zent(kobs,NCIOCH) = 3*1000+NPGPS
           clsid(kobs)(1:8)  = TS_Gpssol(i)%WhiteList%statid
           zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
           zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
           zent(kobs,NCILAT) = TS_Gpssol(i)%WhiteList%lat
           zent(kobs,NCILON) = TS_Gpssol(i)%WhiteList%lon
           zent(kobs,NCIALT) = TS_Gpssol(i)%WhiteList%alt
!                zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr vraiment utile ?
           zent(kobs,NCINLV) = 1
           zent(kobs,NCISTD) = 0
           zwagon(kw,1) = Varno%apdss
           zwagon(kw,3) = TS_Gpssol(i)%WhiteList%obserr
           zwagon(kw,5) = INT(TS_Gpssol(i)%WhiteList%bias*1.e6,JPIM)
           zwagon(kw,2) = TS_Gpssol(i)%WhiteList%dt * &
                        & FLOAT(TS_Gpssol(i)%SlotList(k)%NbSlotObs)
           zwagon(kw,4) = TS_Gpssol(i)%SlotList(k)%Sumvalues / &
                        & TS_Gpssol(i)%SlotList(k)%NbSlotObs - &
                        & TS_Gpssol(i)%WhiteList%bias
        ELSE
           iterr(16) = iterr(16) + 1
           zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCIOCH) = 3110
           IF (GpssolMethod == 'MEAN') zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
           IF (GpssolMethod == 'MEAN') zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
           zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCILAT) = TS_Gpssol(i)%WhiteList%lat
           zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCILON) = TS_Gpssol(i)%WhiteList%lon
           zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCIALT) = TS_Gpssol(i)%WhiteList%alt
           zent(TS_Gpssol(i)%SlotList(k)%IndexKobs,NCISTD) = 0
           zwagon(TS_Gpssol(i)%SlotList(k)%IndexKw,3) = TS_Gpssol(i)%WhiteList%obserr
           zwagon(TS_Gpssol(i)%SlotList(k)%IndexKw,5) = INT(TS_Gpssol(i)%WhiteList%bias*1.e6,JPIM)
           zwagon(TS_Gpssol(i)%SlotList(k)%IndexKw,2) = TS_Gpssol(i)%WhiteList%dt * &
                                                      & FLOAT(TS_Gpssol(i)%SlotList(k)%NbSlotObs)
           zwagon(TS_Gpssol(i)%SlotList(k)%IndexKw,4) = TS_Gpssol(i)%SlotList(k)%Sumvalues / &
                                                      & TS_Gpssol(i)%SlotList(k)%NbSlotObs - &
                                                      & TS_Gpssol(i)%WhiteList%bias
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  IF (lhook) CALL dr_hook('Post_Gpssol',1,zhook_handle)

END SUBROUTINE Post_Gpssol

!**************************************************************************************************
! Subroutine/Function | Post_Atms
! Source Filename     | bator_decodbufr_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : post-processing for ATMS data : averaging
!--------------------------------------------------------------------------------------------------
! History :
!           30/01/2015 LF. Meunier    : Use of kprevobs and kprevw
!           10/08/2015 LF. Meunier    : Add the mandatory switch
!**************************************************************************************************
SUBROUTINE Post_Atms(kprevobs,kprevw,kobs,kw,iterr)
  INTEGER(KIND=jpim), INTENT(IN)                   :: kprevobs
  INTEGER(KIND=jpib), INTENT(IN)                   :: kprevw
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr

  TYPE(AvgMaskDef)                                 :: AvgMask
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL dr_hook('Post_Atms',0,zhook_handle)

  WRITE(batout,'(">>>>>  INFO : ATMS post-processing is starting")')

  AvgMask =  ReadAvgMask('atms')
  CALL PrintAvgMask(AvgMask)

  IF (AvgMask%ref_tdiff /= rabso) THEN
    CALL RadAvgBodies(kprevobs, kprevw, kobs, kw, AvgMask, &
                    & 2,       3,      6,     7,        2,  4, 6,     7)
                    ! Scanline Scanpos Zenith Azimuth | Ch# Tb StdDev Navg
                    ! ----------- ZENTSUP ----------- | ----- ZWAGON -----
  ELSE
    IF (LATMS_MANDATORY_AVG) THEN
      CALL Abor1("Mandatory averaging is requested but no mask file is here.")
    ENDIF
  ENDIF

  CALL FreeAvgMask(AvgMask)

  WRITE(batout,'(">>>>>  INFO : End of ATMS post-processing")')

  IF (lhook) CALL dr_hook('Post_Atms',1,zhook_handle)

END SUBROUTINE Post_Atms

!**************************************************************************************************
! Subroutine/Function | Post_Amsub
! Source Filename     | bator_decodbufr_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : post-processing for AMSUB data : averaging
!--------------------------------------------------------------------------------------------------
! History :
!           30/01/2015 LF. Meunier    : Use of kprevobs and kprevw
!           10/08/2015 LF. Meunier    : Add the mandatory switch
!**************************************************************************************************
SUBROUTINE Post_Amsub(kprevobs,kprevw,kobs,kw,iterr)
  INTEGER(KIND=jpim), INTENT(IN)                   :: kprevobs
  INTEGER(KIND=jpib), INTENT(IN)                   :: kprevw
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr

  TYPE(AvgMaskDef)                                 :: AvgMask
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL dr_hook('Post_Amsub',0,zhook_handle)

  WRITE(batout,'(">>>>>  INFO : AMSU-B post-processing is starting")')

  AvgMask =  ReadAvgMask('amsub')
  CALL PrintAvgMask(AvgMask)

  IF (AvgMask%ref_tdiff /= rabso) THEN
    CALL RadAvgBodies(kprevobs, kprevw, kobs, kw, AvgMask, &
                    & 2,       3,      6,     7,        2,  4, 6,     7)
                    ! Scanline Scanpos Zenith Azimuth | Ch# Tb StdDev Navg
                    ! ----------- ZENTSUP ----------- | ----- ZWAGON -----
  ELSE
    IF (LAMSUB_MANDATORY_AVG) THEN
      CALL Abor1("Mandatory averaging is requested but no mask file is here.")
    ENDIF
  ENDIF

  CALL FreeAvgMask(AvgMask)

  WRITE(batout,'(">>>>>  INFO : End of AMSU-B post-processing")')

  IF (lhook) CALL dr_hook('Post_Amsub',1,zhook_handle)

END SUBROUTINE Post_Amsub

!**************************************************************************************************
! Subroutine/Function | Post_Saphir
! Source Filename     | bator_decodbufr_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 29/01/2015
!--------------------------------------------------------------------------------------------------
! Description : post-processing for SAPHIR data : averaging
!--------------------------------------------------------------------------------------------------
! History :
!           30/01/2015 LF. Meunier    : Use of kprevobs and kprevw
!           10/08/2015 LF. Meunier    : Add the mandatory switch
!**************************************************************************************************
SUBROUTINE Post_Saphir(kprevobs,kprevw,kobs,kw,iterr)
  INTEGER(KIND=jpim), INTENT(IN)                   :: kprevobs
  INTEGER(KIND=jpib), INTENT(IN)                   :: kprevw
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr

  TYPE(AvgMaskDef)                                 :: AvgMask
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL dr_hook('Post_Saphir',0,zhook_handle)

  WRITE(batout,'(">>>>>  INFO : SAPHIR post-processing is starting")')

  AvgMask =  ReadAvgMask('saphir')
  CALL PrintAvgMask(AvgMask)

  IF (AvgMask%ref_tdiff /= rabso) THEN
    CALL RadAvgBodies(kprevobs, kprevw, kobs, kw, AvgMask, &
                    & 2,       3,      6,     7,        2,  4, 6,     7)
                    ! Scanline Scanpos Zenith Azimuth | Ch# Tb StdDev Navg
                    ! ----------- ZENTSUP ----------- | ----- ZWAGON -----
  ELSE
    IF (LSAPHIR_MANDATORY_AVG) THEN
      CALL Abor1("Mandatory averaging is requested but no mask file is here.")
    ENDIF
  ENDIF

  CALL FreeAvgMask(AvgMask)

  WRITE(batout,'(">>>>>  INFO : End of SAPHIR post-processing")')

  IF (lhook) CALL dr_hook('Post_Saphir',1,zhook_handle)

END SUBROUTINE Post_Saphir

!**************************************************************************************************
! Subroutine/Function | Post_Ssmis
! Source Filename     | bator_decodbufr_mod.F90
! Author              | LF. Meunier (CNRM/GMAP/OBS)
! Creation Date       | 14/10/2013
!--------------------------------------------------------------------------------------------------
! Description : post-processing for SSMIS data : averaging + solar zenith angle calculation
!--------------------------------------------------------------------------------------------------
! History :
!           30/01/2015 LF. Meunier    : Use of kprevobs and kprevw
!           10/08/2015 LF. Meunier    : Add the mandatory switch
!**************************************************************************************************
SUBROUTINE Post_Ssmis(kprevobs,kprevw,kobs,kw,iterr)
  INTEGER(KIND=jpim), INTENT(IN)                   :: kprevobs
  INTEGER(KIND=jpib), INTENT(IN)                   :: kprevw
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr

  TYPE(AvgMaskDef)                                 :: AvgMask
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL dr_hook('Post_Ssmis',0,zhook_handle)

  WRITE(batout,'(">>>>>  INFO : SSMIS post-processing is starting")')

  AvgMask =  ReadAvgMask('ssmis')
  CALL PrintAvgMask(AvgMask)

  IF (AvgMask%ref_tdiff /= rabso) THEN
    CALL RadAvgBodies(kprevobs, kprevw, kobs, kw, AvgMask, &
                    & 2,       3,      6,     7,        2,  4, 6,     7)
                    ! Scanline Scanpos Zenith Azimuth | Ch# Tb StdDev Navg
                    ! ----------- ZENTSUP ----------- | ----- ZWAGON -----
  ELSE
    IF (LSSMIS_MANDATORY_AVG) THEN
      CALL Abor1("Mandatory averaging is requested but no mask file is here.")
    ENDIF
  ENDIF

  CALL FreeAvgMask(AvgMask)

  CALL CalcSolarZenith(kobs, 9)
                           ! SolarZenith |
                           ! - ZENTSUP - |

  WRITE(batout,'(">>>>>  INFO : End of SSMIS post-processing")')

  IF (lhook) CALL dr_hook('Post_Ssmis',1,zhook_handle)

END SUBROUTINE Post_Ssmis

!**************************************************************************************************
! Subroutine/Function | bathy
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : bathy data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           18/02/2016 : delete <NULL> characters in s_ident
!**************************************************************************************************
SUBROUTINE bathy(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: iflag, iden_len
  INTEGER(KIND=jpim)                               :: i_ammend, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m,  Tmer, Pres,  dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident

  IF (lhook) CALL Dr_Hook('BATHY',0,zhook_handle)

  iobs0 = kobs
  Pres  = rabso
  iflag = 9999

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001011) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001011))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001011)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NDRIBU
    zent(kobs,NCIOCH) = 1000 * 3 + NBATHY
    zent(kobs,NCIRFL) = 11111
    clsid(kobs)(1:8) = ADJUSTL(s_ident)
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de T
    T2m = rabso
    IF (values(j*kel+tconfig%iindice(012195))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012195))
      kw = kw + 1
      zwagon(kw,1) = Varno%t2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011011)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011012)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011011))
      ff = values(j*kel+tconfig%iindice(011012))
      kw = kw + 1
      zwagon(kw,1) = Varno%u10m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

! --- recuperation et controle de Tmer
    Tmer = rabso
    IF (values(j*kel+tconfig%iindice(007062)) /= rabsi) THEN
      IF (NINT(values(j*kel+tconfig%iindice(007062))) == 0 .AND. &
        & values(j*kel+tconfig%iindice(022043)) /= rabsi) THEN
        Tmer = values(j*kel+tconfig%iindice(022043))
        kw = kw + 1
        zwagon(kw,1) = Varno%ts
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Tmer
        zwagon(kw,5) = iflag
      ENDIF
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('BATHY',1,zhook_handle)

END SUBROUTINE bathy

!**************************************************************************************************
! Subroutine/Function | tesac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : tesac data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           02/11/2013 F. Guillaume : bugfix for identification
!           18/02/2016              : delete <NULL> characters in s_ident
!**************************************************************************************************
SUBROUTINE tesac(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_WmoRegion, i_WmoSubArea, i_BuoyIdent, iflag, iden_len
  INTEGER(KIND=jpim)                               :: i_ammend,ichar0
  CHARACTER(LEN=8)                                 :: s_ident
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Tmer, Pres, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('TESAC',0,zhook_handle)

  iobs0 = kobs
  Pres  = rabso
  iflag = 9999

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation identifiant
    i_WmoRegion = 7
    i_WmoSubArea = 0
    i_BuoyIdent = 0
    s_ident     = ''
    IF (tconfig%iindice(001003) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(001003)) == rabsi) THEN
        i_WmoRegion = 0
      ELSE IF (NINT(values(j*kel+tconfig%iindice(001003))) /= 0) THEN
        i_WmoRegion = NINT(values(j*kel+tconfig%iindice(001003)))
      ENDIF
      IF (values(j*kel+tconfig%iindice(001200)) /= rabsi) i_WmoSubArea = NINT(values(j*kel+tconfig%iindice(001200)))
      IF (values(j*kel+tconfig%iindice(001005)) /= rabsi) i_BuoyIdent = NINT(values(j*kel+tconfig%iindice(001005)))
      WRITE(s_ident,'(3x,i5.5)') (i_WmoRegion * 10000 + i_WmoSubArea * 1000 + i_BuoyIdent)
    ELSE
      IF (values(j*kel+tconfig%iindice(001011)) /= rabsi) THEN
        iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001011))),1000)
        s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001011)))/1000)(1:MIN(iden_len,8))
        ichar0 = index(s_ident,ACHAR(0))
        IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
      ENDIF
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = NDRIBU
    zent(kobs,NCIOCH) = 1000 * 3 + NTESAC
    zent(kobs,NCIRFL) = 11111
!   WRITE(clsid(kobs),'(3x,i5.5)')  (i_WmoRegion * 10000 + i_WmoSubArea * 1000 + i_BuoyIdent)
    clsid(kobs)       = s_ident
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de T
    T2m = rabso
    IF (values(j*kel+tconfig%iindice(012195))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012195))
      kw = kw + 1
      zwagon(kw,1) = Varno%t2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de DD et FF
    dd = rabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011011)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011012)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011011))
      ff = values(j*kel+tconfig%iindice(011012))
      kw = kw + 1
      zwagon(kw,1) = Varno%u10m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

! --- recuperation et controle de Tmer
    Tmer = rabso
    IF (values(j*kel+tconfig%iindice(007062)) /= rabsi ) THEN
      IF (NINT(values(j*kel+tconfig%iindice(007062))) == 0 .AND. &
        & values(j*kel+tconfig%iindice(022043)) /= rabsi) THEN
        Tmer = values(j*kel+tconfig%iindice(022043))
        kw = kw + 1
        zwagon(kw,1) = Varno%ts
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Tmer
        zwagon(kw,5) = iflag
      ENDIF
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('TESAC',1,zhook_handle)

END SUBROUTINE tesac

!**************************************************************************************************
! Subroutine/Function | europrofil
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : europrofil data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           18/02/2016              : delete <NULL> characters in s_ident
!**************************************************************************************************
SUBROUTINE europrofil(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i, jump, iws, indic_sec1
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_indic, i_TypeSta, i_type_mess
  INTEGER(KIND=jpim)                               :: i_ammend, iflag, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, valt, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  INTEGER(KIND=jpim), DIMENSION(jsec1)             :: isect1
  CHARACTER (LEN=jsec1*4)                          :: csec1
  CHARACTER(LEN=8)                                 :: s_ident
  EQUIVALENCE (isect1,csec1)

  IF (lhook) CALL Dr_Hook('EUROPROFIL',0,zhook_handle)

  iobs0     = kobs
  isect1    = ksec1

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- recuperation identifiant
    IF (values(j*kel+tconfig%iindice(001001)) /= rabsi .AND. values(j*kel+tconfig%iindice(001002)) /= rabsi) THEN
      i_Indic = NINT(values(j*kel+tconfig%iindice(001001))) * 1000 + NINT(values(j*kel+tconfig%iindice(001002)))
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF
! --- eventuellement de la section 1 du BUFR
    indic_sec1 = 0
    s_ident   = repeat(" ",8)
    IF (ksec1(1) > 18 .and. ksec0(3) < 4) THEN
      IF (ksec0(3) < 3) THEN
        iws = 15
      ELSE
        iws = 17
      ENDIF
      indic_sec1 = 1
      s_ident(4:8) = csec1(iws*4+1:iws*4+5)
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF
    IF (ksec1(1) >23 .and. ksec0(3) == 4) THEN
      iws = 22
      indic_sec1 = 1
      s_ident(4:8) = csec1(iws*4+1:iws*4+5)
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF
    IF (len(trim(s_ident)) == 0) indic_sec1 = 0

! --- recuperation type de message
    i_type_mess = 15
    IF (values(j*kel+tconfig%iindice(002003)) /= rabsi) THEN
      i_type_mess = NINT(values(j*kel+tconfig%iindice(002003)))
    ENDIF

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de l'altitude
    Valt = rabso
    IF (values(j*kel+tconfig%iindice(007001)) /= rabsi) THEN
      Valt = values(j*kel+tconfig%iindice(007001))
      iflag = 4111
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0  = kw

    zent(kobs,NCIOTP) = NPILOT
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = NEWPPCD + 1000 * i_type_mess
    IF (indic_sec1 == 1) THEN
!      clsid(kobs)(1:3) = repeat(" ",3)
!      clsid(kobs)(4:8) = csec1(iws*4+1:iws*4+5)
       clsid(kobs)    = s_ident
    ELSE
      WRITE(clsid(kobs),'(3x,i5.5)') i_Indic ! identifiant bouee
    ENDIF
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIALT) = valt
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de DD et FF
    DO i=0,(NINT(values(j*kel+tconfig%iindice(031001)))-1)
      dd = rabso
      ff = rabso
      jump = i * tconfig%ioffset(1)
      IF (values(j*kel+tconfig%iindice(011001)+jump) /= rabsi .AND. values(j*kel+tconfig%iindice(011001)+jump) /= 400._jprd .AND.&
        & values(j*kel+tconfig%iindice(011002)+jump) /= rabsi .AND. NINT(values(j*kel+tconfig%iindice(999999)+jump)) == 0 .AND.&
        & values(j*kel+tconfig%iindice(007007)+jump) /= rabsi) THEN
        dd = values(j*kel+tconfig%iindice(011001) + jump)
        ff = values(j*kel+tconfig%iindice(011002) + jump)
        kw = kw + 1
        zwagon(kw,1) = Varno%u
        zwagon(kw,2) = values(j*kel+tconfig%iindice(007007) + jump)
        zwagon(kw,3) = ff
        zwagon(kw,4) = dd
        zwagon(kw,5) = iflag
        IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
      ENDIF
    ENDDO

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('EUROPROFIL',1,zhook_handle)

END SUBROUTINE europrofil

!**************************************************************************************************
! Subroutine/Function | profiler
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/06/2011
!--------------------------------------------------------------------------------------------------
! Description : profiler data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           02/11/2013 F. Guillaume : add altitude datum in ZENT
!**************************************************************************************************
SUBROUTINE profiler(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i,jump
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_Indic
  INTEGER(KIND=jpim)                               :: i_ammend, iflag, Hu
  REAL(KIND=jprd)                                  :: vlat, vlon, valt, T2m, Pmer, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('PROFILER',0,zhook_handle)

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- recuperation identifiant
    IF (values(j*kel+tconfig%iindice(001001)) /= rabsi .AND. values(j*kel+tconfig%iindice(001002)) /= rabsi) THEN
      i_Indic = NINT(values(j*kel+tconfig%iindice(001001))) * 1000 + NINT(values(j*kel+tconfig%iindice(001002)))
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de l'altitude
    Valt = rabso
    IF (values(j*kel+tconfig%iindice(007001)) /= rabsi) THEN
      Valt = values(j*kel+tconfig%iindice(007001))
      iflag = 4111
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0  = kw

    zent(kobs,NCIOTP) = NPILOT
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = NWPPCD
    WRITE(clsid(kobs),'(3x,i5.5)') i_Indic ! identifiant bouee
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIALT) = Valt
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de la pression reduite au niveau de la mer
    Pmer = rabso
    IF (values(j*kel+tconfig%iindice(010051)) /= rabsi) THEN
      Pmer = values(j*kel+tconfig%iindice(010051))
      kw = kw + 1
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pmer
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de T
    T2m = rabso
    IF (values(j*kel+tconfig%iindice(012001)) /= rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012001))
      kw = kw + 1
      zwagon(kw,1) = Varno%t
      zwagon(kw,2) = Valt
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation de l'humidite relative
    Hu = nabso
    IF (values(j*kel+tconfig%iindice(013003)) /= rabsi) THEN
      Hu = NINT(values(j*kel+tconfig%iindice(013003)))
      kw = kw + 1
      zwagon(kw,1) = Varno%rh
      zwagon(kw,2) = Valt
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = iflag
    ENDIF

! --- recuperation et controle de DD et FF
    dd = rabso
    ff = rabso
    IF (values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = Varno%u10m
      zwagon(kw,2) = Pmer
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

! --- recuperation des composantes vents u et v
    DO i=0,tconfig%icheck(1)
      jump = i * tconfig%ioffset(1)
      IF (values(j*kel+tconfig%iindice(011003)+jump) /= rabsi .AND. values(j*kel+tconfig%iindice(011003)+jump) /= 400._jprd .AND.&
        & values(j*kel+tconfig%iindice(011004)+jump) /= rabsi .AND. values(j*kel+tconfig%iindice(025034)+jump) /= rabsi .AND.&
        & values(j*kel+tconfig%iindice(007006)+jump) /= rabsi) THEN
        IF (NINT(values(j*kel+tconfig%iindice(025034)+jump)) == 0) THEN
          kw = kw + 1
          zwagon(kw,1) = Varno%v
          zwagon(kw,2) = values(j*kel+tconfig%iindice(007006) + jump)
          zwagon(kw,3) = values(j*kel+tconfig%iindice(011004) + jump)
          zwagon(kw,4) = values(j*kel+tconfig%iindice(011003) + jump)
          zwagon(kw,5) = iflag
        ENDIF
      ENDIF
    ENDDO

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('PROFILER',1,zhook_handle)

END SUBROUTINE profiler

!**************************************************************************************************
! Subroutine/Function | BuoyOmm
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 31/03/2011
!--------------------------------------------------------------------------------------------------
! Description : Buoy data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!           24/04/2012 F. Guillaume (CNRM/GMAP/OBS) : i_WmoRegion = 0 for antartica (instead of 7)
!**************************************************************************************************
SUBROUTINE BuoyOmm(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_WmoRegion, i_WmoSubArea, i_BuoyIdent, i_TypeSta, i_Nb1, i_Nb2
  INTEGER(KIND=jpim)                               ::  i_ammend,Hu
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Tmer, Pres, Pmer, dd, ff
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('BUOYOMM',0,zhook_handle)

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    i_Nb1 = NINT(values(j*kel+tconfig%iindice(031001)))
    i_Nb2 = NINT(values(j*kel+tconfig%iindice(031001)+2+1+tconfig%ioffset(1)*i_Nb1))

! --- recuperation identifiant
    i_WmoRegion = 7
    i_WmoSubArea = 0
    i_BuoyIdent = 0
    IF (values(j*kel+tconfig%iindice(001003)) /= rabsi) THEN
      i_WmoRegion = MOD(NINT(values(j*kel+tconfig%iindice(001003))),10)
    ENDIF
    IF (values(j*kel+tconfig%iindice(001020)) /= rabsi) i_WmoSubArea = MOD(NINT(values(j*kel+tconfig%iindice(001020))),10)
    IF (values(j*kel+tconfig%iindice(001005)) /= rabsi) i_BuoyIdent = MOD(NINT(values(j*kel+tconfig%iindice(001005))),100000)
! --- recuperation du type de station
    i_TypeSta = 3
    IF (values(j*kel+tconfig%iindice(002001)) /= rabsi) THEN
      i_TypeSta = NINT(values(j*kel+tconfig%iindice(002001)))
    ENDIF

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0  = kw

    zent(kobs,NCIOTP) = NDRIBU
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = NDRBCD
    WRITE(clsid(kobs),'(1x,i7.7)') (1000000 * i_WmoRegion + 100000 * i_WmoSubArea + i_BuoyIdent) ! identifiant bouee
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de la pression et de la pmer
    Pres = rabso
    Pmer = rabso
    IF (values(j*kel+tconfig%iindice(010004)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(010004)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1))
      kw = kw + 1
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ELSE IF (values(j*kel+tconfig%iindice(010051)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1)) /= rabsi) THEN
      Pmer = values(j*kel+tconfig%iindice(010051)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1))
      Pres = -Pmer
      kw = kw + 1
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de Tmer
    Tmer = rabso
    DO i=1, I_Nb1
      IF (values(j*kel+tconfig%iindice(007062)+(i-1)*tconfig%ioffset(1)) /= rabsi) THEN
        IF (NINT(values(j*kel+tconfig%iindice(007062)+(i-1)*tconfig%ioffset(1))) == 0 .AND. &
          & values(j*kel+tconfig%iindice(022043)+(i-1)*tconfig%ioffset(1)) /= rabsi) THEN
          Tmer = values(j*kel+tconfig%iindice(022043)+(i-1)*tconfig%ioffset(1))
          kw = kw + 1
          zwagon(kw,1) = Varno%ts
          zwagon(kw,2) = Pres
          zwagon(kw,3) = rabso
          zwagon(kw,4) = Tmer
          zwagon(kw,5) = 2048
        ENDIF
      ENDIF
    ENDDO

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012101)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1)) /= rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012101)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1))
      kw = kw + 1
      zwagon(kw,1) = Varno%t2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(012103)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1)) /= rabsi) THEN
      Td = values(j*kel+tconfig%iindice(012103)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1))
    ENDIF

! --- calcul de l'humidite a 2m
    Hu = nabso
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
      Hu = NINT(100. * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = Varno%td2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de DD et FF
    dd = rabso
    ff = rabso
    IF (values(j*kel+tconfig%iindice(011001)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1))
      kw = kw + 1
      zwagon(kw,1) = Varno%u10m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = dd
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(011002)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1)) /= rabsi) THEN
      ff = values(j*kel+tconfig%iindice(011002)+(i_Nb1+i_Nb2-2)*tconfig%ioffset(1))
      zwagon(kw,3) = ff
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('BUOYOMM',1,zhook_handle)

END SUBROUTINE BuoyOmm

!**************************************************************************************************
! Subroutine/Function | Atms
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 08/02/2012
!--------------------------------------------------------------------------------------------------
! Description :  Decoding software for ATMS data
!--------------------------------------------------------------------------------------------------
! History :
!           04/09/2013 LF. Meunier  : Ajout d'un controle sur l'altitude station
!**************************************************************************************************
SUBROUTINE Atms(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0
  INTEGER(KIND=jpim)                :: ifov,iscl,inbchannels
  INTEGER(KIND=jpim)                :: num_sat, sensor, inddate, iprodsec
  INTEGER(KIND=jpib)                :: kw0
  REAL(KIND=jprd)                   :: vlat, vlon, Tb
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('ATMS',0,zhook_handle)

  iobs0    = kobs

! - boucle sur les subsets
    DO j=0, ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(ts_atms(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- recuperation et test du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005043)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005043)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! --- selection des observation en FOV et SCANLINE
      IF (.NOT.(SelSclAndFov(iscl,ifov,ts_atms(num_sat)%t_select))) THEN
        CYCLE
      ENDIF

! --- recuperation et test des Latitude et Longitude
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(verifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! --- recuperation du sensor et traitement
      IF (values(j*kel+tconfig%iindice(002019)) /= rabsi) THEN
        sensor = NINT(values(j*kel+tconfig%iindice(002019)))
        SELECT CASE (ts_atms(num_sat)%t_satsens%ModSensor)
        CASE (-1)
        CASE (-9)
          iterr(6) = iterr(6) + 1
          CYCLE
        CASE DEFAULT
          CALL PrintSelect(ts_atms(num_sat)%t_satsens,num_sat,sensor)
          sensor = ts_atms(num_sat)%t_satsens%ModSensor
        END SELECT
      ELSE
        iterr(6) = iterr(6) + 1
        CYCLE
      ENDIF

! --- recuperation et controle du sous-centre d'origine
      iprodsec = ksec1(16)
      IF (iprodsec == 0 .AND. values(j*kel+tconfig%iindice(001034)) /= RABSI ) THEN
        iprodsec = NINT(values(j*kel+tconfig%iindice(001034)))
      ENDIF

! --- controle de coherence du nombre de canaux attendus
      inbchannels = NINT(values(j*kel+tconfig%iindice(031002)))
      IF (values(j*kel+tconfig%iindice(031002)) == rabsi .OR. inbchannels /= TS_Atms(-1)%t_select%NbChannels) THEN
        iterr(10) = iterr(10) + 1
        CYCLE
      ENDIF

      kobs = kobs + 1

! --- recuperation de l'observation
      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = iprodsec*1000000+ksec1(3)*1000+NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat
      zent(kobs,NCIALT) = values(j*kel+tconfig%iindice(007002))
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIRLN) = ktdlst(1)

      zentsup(kobs,1)   = sensor
      zentsup(kobs,2)   = iscl
      zentsup(kobs,3)   = ifov
      zentsup(kobs,5)   = values(j*kel+tconfig%iindice(007002))   ! hauteur station
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007024))   ! sat. zenith angle
      zentsup(kobs,7)   = values(j*kel+tconfig%iindice(005021))   ! azimuth
      zentsup(kobs,9)   = values(j*kel+tconfig%iindice(007025))   ! solar zenith angle
      zentsup(kobs,10)  = values(j*kel+tconfig%iindice(005022))   ! solar azimuth

      IF (zent(kobs,ncialt) < SATMINALTI) THEN
        zent(kobs,NCIALT) = rabso
        zentsup(kobs,5)   = rabso
      ENDIF

      kw0     = 0

      DO jc=0, inbchannels - 1
        Tb = values(j*kel+tconfig%iindice(012163)+(jc*tconfig%ioffset(1)))
        IF (SelChannels(NINT(values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))),TS_ATMS(num_sat)%t_select)) THEN
          IF (Tb > 85. .AND. Tb < 330.) THEN
            kw0                = kw0 + 1
            zwagon((kw0+kw),1) = Varno%rawbt
            zwagon((kw0+kw),2) = values(j*kel+tconfig%iindice(005042)+(jc*tconfig%ioffset(1)))  ! numero de canal
            zwagon((kw0+kw),4) = Tb                                                             ! temperatures de brillance
            zwagon((kw0+kw),5) = 32783
          ENDIF
        ENDIF
      ENDDO

! --- il faut que tous les canaux selectionnes soient corrects
      IF (kw0 == 0) THEN
        kobs = kobs - 1
        iterr(7) = iterr(7) + 1
      ELSE
        kw = kw + kw0
        zent(kobs,NCINLV) = kw0
      ENDIF
    ENDDO

IF (lhook) CALL Dr_Hook('ATMS',1,zhook_handle)

END SUBROUTINE atms


!**************************************************************************************************
! Subroutine/Function | temp
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : temp (309052)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Temp(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('Temp',0,zhook_handle)

  IdRadiosonde       = 255
  TypeMessage        = NTEMP
<<<<<<< HEAD
  SousTypeMessage    = (/NLBTEM,NSBTEM,NDBTEM/)
=======
  SousTypeMessage    = (/NLDTCD,NSHTCD,NMBTMP/)
>>>>>>> mf-CY46T1_bf.02
  Vertical_Unit_Flag = 11

  CALL Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('Temp',1,zhook_handle)

END SUBROUTINE Temp


!**************************************************************************************************
! Subroutine/Function | tempdrop
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : temp (309053)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE TempDrop(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('TempDrop',0,zhook_handle)

  IdRadiosonde       = 255
  TypeMessage        = NTEMP
  SousTypeMessage    = (/NTDROP,NTDROP,NTDROP/)
  Vertical_Unit_Flag = 11

  CALL Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('TempDrop',1,zhook_handle)

END SUBROUTINE TempDrop


!**************************************************************************************************
! Subroutine/Function | PilotPa
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : Pilot (309050)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE PilotPa(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('PilotPa',0,zhook_handle)

  IdRadiosonde       = 15
  TypeMessage        = NPILOT
  SousTypeMessage    = (/NLDPCD,NSHPCD,NMBPLT/)
  Vertical_Unit_Flag = 11

  CALL Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('PilotPa',1,zhook_handle)

END SUBROUTINE PilotPa


!**************************************************************************************************
! Subroutine/Function | PilotM
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : PilotM (309051)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE PilotM(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprd)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('PilotM',0,zhook_handle)

  IdRadiosonde       = 15
  TypeMessage        = NPILOT
  SousTypeMessage    = (/NLDPCD,NSHPCD,NMBPLT/)
  Vertical_Unit_Flag = 12

  CALL Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('PilotM',1,zhook_handle)

END SUBROUTINE PilotM


!**************************************************************************************************
! Subroutine/Function | radiosondage
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : temp, tempdrop, pilot data Bufr to bator converter (309050 309051 309052 309053)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(3), INTENT(IN)     :: SousTypeMessage
  INTEGER(KIND=jpim),INTENT(IN)                    :: IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i,iretalloc,i1,i2,iz
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate, iflag_omm, iflag_odb, NbValidLevel,FcqInfo
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: Pos_null
<<<<<<< HEAD
  REAL(KIND=jprd)                                  :: zz1,zz2,zdeltaz,ZLimit
  REAL(KIND=jprd), DIMENSION(103)                  :: zatmstd
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle,zz1,zz2,zdeltaz,ZLimit
  REAL(KIND=jprd), DIMENSION(103)                  :: zatmstd
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=20)                                :: s_nom_brut
  INTEGER(KIND=jpim)                               :: force_profil
  INTEGER(KIND=jpim), DIMENSION(:),ALLOCATABLE     :: ielimine,ilayer
  INTEGER(KIND=jpim), DIMENSION(12), PARAMETER     :: NivStdMod = (/95000,90000,80000,75000,65000,60000,55000,45000,35000,&
                                                      & 27500,22500,17500/)
  TYPE(TempOmm) :: Message

  IF (lhook) CALL Dr_Hook('RADIOSONDAGE',0,zhook_handle)

  zatmstd(1:103)=(/                            0._JPRD,   40._JPRD,   80._JPRD,  120._JPRD,  160._JPRD, &
       &             200._JPRD,  243._JPRD,  287._JPRD,  333._JPRD,  384._JPRD,  440._JPRD,  500._JPRD, &
       &             566._JPRD,  637._JPRD,  714._JPRD,  798._JPRD,  888._JPRD,  986._JPRD, 1092._JPRD, &
       &            1206._JPRD, 1328._JPRD, 1459._JPRD, 1600._JPRD, 1750._JPRD, 1910._JPRD, 2080._JPRD, &
       &            2261._JPRD, 2452._JPRD, 2653._JPRD, 2865._JPRD, 3087._JPRD, 3319._JPRD, 3561._JPRD, &
       &            3811._JPRD, 4079._JPRD, 4335._JPRD, 4607._JPRD, 4885._JPRD, 5168._JPRD, 5455._JPRD, &
       &            5745._JPRD, 6038._JPRD, 6331._JPRD, 6624._JPRD, 6915._JPRD, 7205._JPRD, 7494._JPRD, &
       &            7783._JPRD, 8072._JPRD, 8361._JPRD, 8650._JPRD, 8941._JPRD, 9232._JPRD, 9524._JPRD, &
       &            9817._JPRD,10110._JPRD,10403._JPRD,10696._JPRD,10987._JPRD,11278._JPRD,11569._JPRD, &
       &           11861._JPRD,12157._JPRD,12455._JPRD,12675._JPRD,13062._JPRD,13371._JPRD,13684._JPRD, &
       &           14000._JPRD,14319._JPRD,14640._JPRD,14962._JPRD,15289._JPRD,15633._JPRD,16001._JPRD, &
       &           16403._JPRD,16846._JPRD,17337._JPRD,17881._JPRD,18484._JPRD,19147._JPRD,19876._JPRD, &
       &           20671._JPRD,21535._JPRD,22476._JPRD,23514._JPRD,24666._JPRD,25945._JPRD,27362._JPRD, &
       &           28926._JPRD,30642._JPRD,32511._JPRD,34538._JPRD,36719._JPRD,39048._JPRD,41518._JPRD, &
       &           44118._JPRD,46836._JPRD,49658._JPRD,52561._JPRD,55511._JPRD,58495._JPRD,65005._JPRD /)

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- recuperation du nombre de niveaux
    IF (values(j*kel+tconfig%iindice(031002)) /= rabsi .AND. values(j*kel+tconfig%iindice(031002)) > 0._jprd) THEN
      Message%Head%NbLevels = NINT(values(j*kel+tconfig%iindice(031002)))
      ALLOCATE(Message%Bodies(Message%Head%NbLevels),STAT=iretalloc)
      IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot allocate Message%Bodies(:)")

! --- recuperation et controle de la date uniquement si = rabsi
      t_date(:) = 0._jprd
      inddate = tconfig%iindice(004001)
#ifdef OLDBUFR
      t_date(1:5) = INT(values(j*kel+inddate:j*kel+inddate+4))
      IF (t_date(6) == rabsi .OR. tconfig%iindice(004006) == -1 ) THEN
        t_date(6) = 0_jpim
      ELSE
        t_date(6) = INT(values(j*kel+inddate+6))
      ENDIF
#else
      t_date(1:6) = values(j*kel+inddate:j*kel+inddate+5)
      IF (t_date(6) == rabsi ) t_date(6) = 0._jprd
<<<<<<< HEAD
#endif
=======
>>>>>>> mf-CY46T1_bf.02
      IF (ANY(t_date(1:6) == rabsi)) THEN
        iterr(3) = iterr(3) + 1
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
      Message%Head%Date  = t_date(1)*10000+t_date(2)*100+t_date(3)
      Message%Head%Heure = t_date(4)*10000+t_date(5)*100+t_date(6)

! --- controle lat/lon
      Message%Head%latitude  = values(j*kel+tconfig%iindice(005001))
      Message%Head%longitude = values(j*kel+tconfig%iindice(006001))
      IF (ABS(Message%Head%latitude) > 90. .OR. ABS(Message%Head%longitude) > 180.) THEN
        iterr(5) = iterr(5) + 1
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recupration du type de radiosonde
    Message%Head%radiosonde = IdRadiosonde
!    Message%Head%radiosonde = 255
    IF (values(j*kel+tconfig%iindice(002011)) /= rabsi) THEN
      Message%Head%radiosonde = NINT(values(j*kel+tconfig%iindice(002011)))
    ENDIF

! --- recuperation de l'amendement
    Message%Head%ammendement = ksec1(4)

! --- recuperation du type de message
    Message%Head%TypeMessage = TypeMessage

! --- recuperation du sous type de message (pour BUFR v.3 et v.4)
    IF (Ksec1(2) == 4) THEN
      SELECT CASE (Ksec1(17))
      CASE (1,4)
        Message%Head%STypeMessage = SousTypeMessage(1)
      CASE (2,5)
        Message%Head%STypeMessage = SousTypeMessage(2)
      CASE (3,6)
        Message%Head%STypeMessage = SousTypeMessage(3)
      CASE (7)
        Message%Head%STypeMessage = SousTypeMessage(1)
      CASE DEFAULT
        Message%Head%STypeMessage = SousTypeMessage(1)
        print *, "*** WARNING : sous-type incorrect ksec1(17)= ",ksec1(17), &
               & " Identifiant : ", NINT(values(j*kel+tconfig%iindice(001001)))*1000 &
               &                  + NINT(values(j*kel+tconfig%iindice(001002)))
        print *, "*** force au sous-type :",SousTypeMessage(1)
      END SELECT
    ELSE
      SELECT CASE (Ksec1(7))
      CASE (1,4,91,101,109,112)
        Message%Head%STypeMessage = SousTypeMessage(1)
      CASE (2,5,92,102,111,113)
        Message%Head%STypeMessage = SousTypeMessage(2)
      CASE (3,6)
        Message%Head%STypeMessage = SousTypeMessage(3)
      CASE (7)
        Message%Head%STypeMessage = SousTypeMessage(1)
      CASE DEFAULT
        Message%Head%STypeMessage = SousTypeMessage(1)
        print *, "*** WARNING :sous-type incorrect ksec1(7)= ",ksec1(7), &
               & " Identifiant : ", NINT(values(j*kel+tconfig%iindice(001001)))*1000 &
               &                  + NINT(values(j*kel+tconfig%iindice(001002)))
        print *, "*** force au sous-type :",SousTypeMessage(1)
      END SELECT
    ENDIF

! --- informations necessaires pour fcqodb.F90
    FcqInfo = Message%Head%TypeMessage * 100000 + &
            & Message%Head%STypeMessage * 100 + &
            & Vertical_Unit_Flag
#ifdef OLDBUFR
    SELECT CASE (FcqInfo)                        ! on ne doit pas rencontrer d'autres cas
    CASE (503511,503611,503711)
      Message%Head%FcqInfo = 52
      ZLimit = 10000._jprd
    CASE (513511)
      Message%Head%FcqInfo = 53
      ZLimit = 10000._jprd
    CASE (603211,603311,613211)
      Message%Head%FcqInfo = 50
      ZLimit = 10000._jprd
    CASE (603212,603312,613212)
      Message%Head%FcqInfo = 51
      ZLimit = -16179.7_jprd
<<<<<<< HEAD
    END SELECT
#else
    SELECT CASE (FcqInfo)                        ! on ne doit pas rencontrer d'autres cas
    CASE (503511,503611,503711,510911,511111)
      Message%Head%FcqInfo = 52
      ZLimit = 10000._jprd
    CASE (513511)
      Message%Head%FcqInfo = 53
      ZLimit = 10000._jprd
    CASE (603211,603311,613211,611211,611311)
      Message%Head%FcqInfo = 50
      ZLimit = 10000._jprd
    CASE (603212,603312,613212,611212,611312)
      Message%Head%FcqInfo = 51
      ZLimit = -16179.7_jprd
=======
>>>>>>> mf-CY46T1_bf.02
    END SELECT
#endif

! --- recuperation WMO number ou de l'identifiant
    Message%Head%identifiant = ""
    IF (Message%Head%STypeMessage == 135) THEN
      s_nom_brut = ADJUSTL(CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000))
      Pos_null = INDEX(s_nom_brut,ACHAR(0))
      IF (Pos_null > 1) THEN
        Message%Head%identifiant(1:Pos_null-1) = s_nom_brut(1:Pos_null-1)
      ELSE IF (Pos_null == 0) THEN
        Message%Head%identifiant(1:MIN(LEN_TRIM(s_nom_brut),8)) = s_nom_brut(1:MIN(LEN_TRIM(s_nom_brut),8))
      ENDIF
    ELSE
      IF (Message%Head%STypeMessage /= SousTypeMessage(1) .AND. (values(j*kel+tconfig%iindice(001001)) == rabsi .OR. &
        & values(j*kel+tconfig%iindice(001002)) == rabsi)) THEN
        s_nom_brut = ADJUSTL(CVALS(NINT(values(j*kel+tconfig%iindice(001011)))/1000))
        Pos_null = INDEX(s_nom_brut,ACHAR(0))
        IF (Pos_null > 1) THEN
          Message%Head%identifiant(1:Pos_null-1) = s_nom_brut(1:Pos_null-1)
        ELSE IF (Pos_null == 0) THEN
          Message%Head%identifiant(1:MIN(LEN_TRIM(s_nom_brut),8)) = s_nom_brut(1:MIN(LEN_TRIM(s_nom_brut),8))
        ENDIF
      ELSE
        IF (values(j*kel+tconfig%iindice(001001)) == rabsi .OR. values(j*kel+tconfig%iindice(001002)) == rabsi) THEN
          DEALLOCATE(Message%Bodies,STAT=iretalloc)
          IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
          CYCLE
        ELSE  
          WRITE(Message%Head%identifiant,'(3x,i5.5)')  NINT(values(j*kel+tconfig%iindice(001001)))*1000 &
                                                 & + NINT(values(j*kel+tconfig%iindice(001002)))
        ENDIF
      ENDIF
    ENDIF

! --- recuperation et controle de la temperature de la mer
    Message%Head%Tmer = rabso
    IF (tconfig%iindice(022043) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(022043)) /= rabsi) THEN
        Message%Head%Tmer = values(j*kel+tconfig%iindice(022043))
      ENDIF
    ENDIF

! --- recuperation et controle de l'altitude
    Message%Head%altitude = rabso
    IF (values(j*kel+tconfig%iindice(007007)) /= rabsi) THEN
      Message%Head%altitude = values(j*kel+tconfig%iindice(007007))
    ELSEIF (values(j*kel+tconfig%iindice(007030)) /= rabsi) THEN
      Message%Head%altitude = values(j*kel+tconfig%iindice(007030))
    ENDIF

    Message%bodies(:)%T2m       = rabso
    Message%bodies(:)%Td        = rabso
    Message%bodies(:)%NivPress  = rabso
    Message%bodies(:)%Geopo     = rabso
    Message%bodies(:)%DeltaLat  = 0.
    Message%bodies(:)%DeltaLon  = 0.
    Message%bodies(:)%DeltaTime = 0.
    Message%bodies(:)%dd        = rabso
    Message%bodies(:)%ff        = rabso
    Message%bodies(:)%Flag      = rabso

    force_profil = 0  ! on force de faire un profil au depart
    NbValidLevel = Message%Head%NbLevels
    DO i = 0, Message%Head%NbLevels - 1
      SELECT CASE (Vertical_Unit_Flag)
      CASE (11)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007004)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007004)) > 0._jprd) THEN
          Message%bodies(i+1)%NivPress = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007004))
          iflag_odb = 0
          IF (ANY(NINT(Message%bodies(i+1)%NivPress) .EQ. NivStdMod(:))) iflag_odb = IBSET(iflag_odb,8)
        ELSE
          NbValidLevel = NbValidLevel - 1
          CYCLE
        ENDIF
      CASE(12)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007009)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007009)) > 0._jprd) THEN
          Message%bodies(i+1)%NivPress = -(values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007009)) * RG)
          iflag_odb = 0
        ELSE
          NbValidLevel = NbValidLevel - 1
          CYCLE
        ENDIF
      END SELECT

#ifdef OLDBUFR
      SELECT CASE (Message%Head%STypeMessage)
      CASE (32,33,35,36)
! Vertical sounding significance (OLD TEMP BUFR)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008001)) /= rabsi) THEN
          iflag_omm = NINT(values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008001)))
          IF (iflag_omm /= 127) THEN !          iflag_odb = 0
            IF (IBITS(iflag_omm,6,1) == 1) iflag_odb = IBSET(iflag_odb,9) !surface
            IF (IBITS(iflag_omm,5,1) == 1) iflag_odb = IBSET(iflag_odb,8) !standard level
            IF (IBITS(iflag_omm,4,1) == 1) iflag_odb = IBSET(iflag_odb,7) !tropopause
            IF (IBITS(iflag_omm,3,1) == 1) iflag_odb = IBSET(iflag_odb,6) !max wind level
            IF (IBITS(iflag_omm,2,1) == 1) iflag_odb = IBSET(iflag_odb,5) !significant tempe level
            IF (IBITS(iflag_omm,1,1) == 1) iflag_odb = IBSET(iflag_odb,4) !significant wind level
            iflag_odb = IBSET(iflag_odb,Vertical_Unit_Flag)                !  vertical coordinate in Pa or m.
            IF (IBITS(iflag_odb,8,1) == 1 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,14) ! Part C 
            ENDIF
            IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part D
              iflag_odb = IBSET(iflag_odb,14) ! Part D
            ENDIF
            IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress >= ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part B
            ENDIF
            IF (Vertical_Unit_Flag == 12) Message%bodies(i+1)%NivPress = ABS(Message%bodies(i+1)%NivPress)
            Message%Bodies(i+1)%Flag = iflag_odb
          ENDIF
        ENDIF
      CASE DEFAULT
#endif
! Extended vertical sounding significance
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008042)) /= rabsi) THEN
        iflag_omm = NINT(values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008042)))
        IF (iflag_omm /= 262143) THEN
!          iflag_odb = 0
          IF (IBITS(iflag_omm,17,1) == 1) iflag_odb = IBSET(iflag_odb,9) !surface
          IF (IBITS(iflag_omm,16,1) == 1) iflag_odb = IBSET(iflag_odb,8) !standard level
          IF (IBITS(iflag_omm,15,1) == 1) iflag_odb = IBSET(iflag_odb,7) !tropopause
          IF (IBITS(iflag_omm,14,1) == 1) iflag_odb = IBSET(iflag_odb,6) !max wind level
          IF (IBITS(iflag_omm,13,1) == 1) iflag_odb = IBSET(iflag_odb,5) !significant tempe level
          IF (IBITS(iflag_omm,11,1) == 1) iflag_odb = IBSET(iflag_odb,4) !significant wind level
          iflag_odb = IBSET(iflag_odb,Vertical_Unit_Flag)                ! vertical coordinate in Pa or m.
          IF (IBITS(iflag_odb,8,1) == 1 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,14) ! Part C
          ENDIF
          IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part D
              iflag_odb = IBSET(iflag_odb,14) ! Part D
          ENDIF
           IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress >= ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part B
          ENDIF
          IF (Vertical_Unit_Flag == 12) Message%bodies(i+1)%NivPress = ABS(Message%bodies(i+1)%NivPress)
          Message%Bodies(i+1)%Flag = iflag_odb
        ENDIF
      ENDIF
#ifdef OLDBUFR
      END SELECT
#endif

      SELECT CASE (Message%Head%TypeMessage)
      CASE (5)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012101)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012101)) > 0._jprd) THEN
          Message%bodies(i+1)%T2m = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012101))
        ENDIF
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012103)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012103)) > 0._jprd) THEN
          Message%bodies(i+1)%Td = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012103))
        ENDIF
#ifdef OLDBUFR
        SELECT CASE (Message%Head%STypeMessage)
        CASE (32,33,35,36)
          IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010003)) /= rabsi .AND. &
            & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010003)) > 0._jprd ) THEN
            Message%bodies(i+1)%Geopo = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010003))
          ENDIF
        CASE DEFAULT
          IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010009)) /= rabsi) THEN
            Message%bodies(i+1)%Geopo = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010009)) * RG
          ENDIF
        END SELECT
#else
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010009)) /= rabsi) THEN
          Message%bodies(i+1)%Geopo = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010009)) * RG
        ENDIF
#endif
      END SELECT
#ifdef OLDBUFR
        SELECT CASE (Message%Head%STypeMessage)
        CASE (32,33,35,36)
            Message%bodies(i+1)%DeltaLat = 0.0
            Message%bodies(i+1)%DeltaLon = 0.0
            Message%bodies(i+1)%DeltaTime = 0.0
            force_profil = 0 ! on autorise un traitement type 'avion'
        CASE DEFAULT
          IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(005015)) /= rabsi) THEN
            Message%bodies(i+1)%DeltaLat = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(005015))
            force_profil = 1 ! on autorise un traitement type 'avion'
          ENDIF
          IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(006015)) /= rabsi) THEN
            Message%bodies(i+1)%DeltaLon = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(006015))
            force_profil = 1 ! on autorise un traitement type 'avion'
          ENDIF
          IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(004086)) /= rabsi) THEN
            Message%bodies(i+1)%DeltaTime = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(004086))
            force_profil = 1 ! on autorise un traitement type 'avion'
          ENDIF
        END SELECT
#else
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(005015)) /= rabsi) THEN
        Message%bodies(i+1)%DeltaLat = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(005015))
        force_profil = 1 ! on autorise un traitement type 'avion'
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(006015)) /= rabsi) THEN
        Message%bodies(i+1)%DeltaLon = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(006015))
        force_profil = 1 ! on autorise un traitement type 'avion'
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(004086)) /= rabsi) THEN
        Message%bodies(i+1)%DeltaTime = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(004086))
        force_profil = 1 ! on autorise un traitement type 'avion'
      ENDIF
#endif
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011001)) /= rabsi) THEN
        Message%bodies(i+1)%dd = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011001))
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011002)) /= rabsi) THEN
        Message%bodies(i+1)%ff = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011002))
      ENDIF
    ENDDO
    Message%Head%NbLevels = NbValidLevel

!FGFG type de temp 0=TAC, 1=std, 2=HR
    IF (Message%Head%ammendement < 50 .AND. Message%Head%NbLevels > NbMinLevelHr) Message%Head%FcqInfo  = Message%Head%FcqInfo+200
    IF (Message%Head%ammendement < 50 .AND. Message%Head%NbLevels <= NbMinLevelHr) Message%Head%FcqInfo = Message%Head%FcqInfo+100

!FGFG on supprime tout ce qui n'est pas avec delta lat/lon/time pour les temp
    SELECT CASE (Message%Head%TypeMessage*10+force_profil)
    CASE (50)
      IF (ElimTemp0) THEN
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
    CASE (60)
      IF (ElimPilot0) THEN
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
    END SELECT

    select case (Message%Head%TypeMessage)
    case (5)
    if (Message%Head%NbLevels > NbMinLevelHr) then
      allocate(ielimine(Message%Head%NbLevels),stat=iretalloc)
      allocate(ilayer(Message%Head%NbLevels),stat=iretalloc)
      ielimine(:)=0
      do i1 = 1, Message%Head%NbLevels
        ilayer(i1)=103
        do iz=2,103
          if(Message%bodies(i1)%Geopo < (zatmstd(iz)*9.81_JPRD) ) then
            ilayer(i1)=iz-1
            exit
          endif
        enddo
      enddo
      do i1 = 2, Message%Head%NbLevels
        if (IBITS(NINT(Message%Bodies(i1)%Flag),8,1) == 1) cycle
        zz1=Message%bodies(i1)%Geopo
        zdeltaz=(zatmstd(ilayer(i1)+1)-zatmstd(ilayer(i1)))*9.81_JPRD/(real(NFREQVERT_TPHR)/51._JPRD)
        do i2 = 1,i1-1
          if ( ielimine(i2) == 0 ) then
            zz2=Message%bodies(i2)%Geopo
            if ( abs(zz2-zz1) < zdeltaz ) then
              ielimine(i1)=1
              Message%bodies(i1)%T2m       = rabso
              Message%bodies(i1)%Td        = rabso
              Message%bodies(i1)%NivPress  = rabso
              Message%bodies(i1)%Geopo     = rabso
              Message%bodies(i1)%dd        = rabso
              Message%bodies(i1)%ff        = rabso
              Message%bodies(i1)%Flag      = rabso
              exit
            endif
          endif
        enddo
      enddo
      do i1 = 2, Message%Head%NbLevels
        if (IBITS(NINT(Message%Bodies(i1)%Flag),8,1) == 1) cycle
        if ( ielimine(i1) == 0 ) then
          zz1=Message%bodies(i1)%Geopo
          zdeltaz=(zatmstd(ilayer(i1)+1)-zatmstd(ilayer(i1)))*9.81_JPRD/(real(NFREQVERT_TPHR)/102._JPRD)
          do i2 = 1,i1-1
            if ( (ielimine(i2) == 0) .AND. (ilayer(i2) == ilayer(i1)) ) then
              zz2=Message%bodies(i2)%Geopo
              if ( abs(zz2-zz1) < zdeltaz ) then
                ielimine(i1)=1
                Message%bodies(i1)%T2m       = rabso
                Message%bodies(i1)%Td        = rabso
                Message%bodies(i1)%NivPress  = rabso
                Message%bodies(i1)%Geopo     = rabso
                Message%bodies(i1)%dd        = rabso
                Message%bodies(i1)%ff        = rabso
                Message%bodies(i1)%Flag      = rabso
                exit
              endif
            endif
          enddo
        endif
      enddo

      write(batout,'("  - ON CONSERVE ",I4," NIVEAUX SUR ",I4)') Message%Head%NbLevels-sum(ielimine),Message%Head%NbLevels
      deallocate(ielimine,stat=iretalloc)
      deallocate(ilayer,stat=iretalloc)
      IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate ielimine(:)")
    endif
    end select

    IF (TempSondOrTraj) THEN
      IF (force_profil == 1 .and. TempSondSplit) THEN
        WRITE(batout,'("  - on demande un profil avec decoupage")')
        CALL Post_Radiosondage2(kobs,kw,Message,t_date,TabSlots,iterr)
      ELSE
!        WRITE(batout,*) "  - on demande un profil simple"
        CALL Post_Radiosondage1(kobs,kw,Message,t_date,TabSlots,iterr)
      ENDIF
    ELSE
      IF (force_profil == 0) THEN
!        WRITE(batout,*) "  - on force un profil simple"
        CALL Post_Radiosondage1(kobs,kw,Message,t_date,TabSlots,iterr)
      ELSE
        WRITE(batout,'("  - on demande une trajectoire")')
        CALL Post_Radiosondage3(kobs,kw,Message,t_date,TabSlots,iterr)
      ENDIF
    ENDIF

    DEALLOCATE(Message%Bodies,STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")

  ENDDO

  IF (lhook) CALL Dr_Hook('RADIOSONDAGE',1,zhook_handle)

END SUBROUTINE Radiosondage


!**************************************************************************************************
! Subroutine/Function | Post_Radiodondage1
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : post-processing for Temp(Omm) data : driven by namelist variables 'TempSondOrTraj'
!                                                    and 'TempSondSplit' to get vertical sounding.
!                                                    - TempSondOrTraj = .TRUE.
!                                                    - TempSondSplit = .FALSE.
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Post_Radiosondage1(kobs,kw,Message,t_date,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  TYPE(TempOmm), INTENT(IN)                        :: Message
  REAL(KIND=jprd),DIMENSION(6),INTENT(IN)          :: t_date
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: i,kw0
  REAL(KIND=jprd)                                  :: Hu
  REAL(KIND=jprd)                                  :: zdelta, zes, zesop, zqs, zq, zqeefh
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle

#include "fcttrmd.func.h"
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('POST_RADIOSONDAGE1',0,zhook_handle)

! --- controle de la date uniquement si dans fenetre d'assimilation
  IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
    iterr(3) = iterr(3) + 1
  ELSE

    kobs = kobs + 1

    zent(kobs,NCIOTP) = Message%Head%Typemessage
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = 1000 * Message%Head%Radiosonde + Message%Head%STypemessage
    zent(kobs,NCIDAT) = Message%Head%Date
    zent(kobs,NCIETM) = Message%Head%Heure
    zent(kobs,NCILAT) = Message%Head%latitude
    zent(kobs,NCILON) = Message%Head%longitude
    zent(kobs,NCIALT) = Message%Head%altitude
    zent(kobs,NCIRLN) = Message%Head%FcqInfo
    zent(kobs,NCISTD) = Message%Head%ammendement
    clsid(kobs)       = Message%Head%identifiant

    kw0 = kw

! --- recuperation et controle de Tmer
    IF (Message%Head%Tmer /= rabso) THEN
      kw = kw + 1
      zwagon(kw,1) = Varno%ts
      zwagon(kw,4) = Message%Head%Tmer
      zwagon(kw,5) = 10752
    ENDIF

    IF (Message%Head%NbLevels > NbTempMaxLevels) THEN
      WRITE(batout,'(A8," : nbniv (",I5,") > max (",I5,") ")') clsid(kobs),Message%Head%NbLevels,NbTempMaxLevels
    ENDIF
    DO i=1,MIN(Message%Head%NbLevels,NbTempMaxLevels)
      IF (Message%Bodies(i)%Geopo /= rabso) THEN
        kw             = kw + 1
        zwagon(kw,1)   = Varno%z
        zwagon(kw,2)   = Message%Bodies(i)%NivPress
        zwagon(kw,3)   = rabso
        zwagon(kw,4)   = Message%Bodies(i)%Geopo
        zwagon(kw,5)   = Message%Bodies(i)%Flag
      ENDIF

! --- recuperation et controle de T et TD
      IF (Message%Bodies(i)%T2m /= rabso.AND. & 
        & Message%Bodies(i)%T2m > 100._jprd ) THEN
        kw             = kw + 1
        IF (IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
          zwagon(kw,1) = Varno%t2m
        ELSE
          zwagon(kw,1) = Varno%t
        ENDIF
        zwagon(kw,2)   = Message%Bodies(i)%NivPress
        zwagon(kw,3)   = rabso
        zwagon(kw,4)   = Message%Bodies(i)%T2m
        zwagon(kw,5)   = Message%Bodies(i)%Flag

! --- calcul de l'humidite a 2m
        IF (Message%Bodies(i)%Td /= rabso     .AND. & 
          & Message%Bodies(i)%Td >  100._jprd .AND. & 
          & Message%Bodies(i)%Td <= Message%Bodies(i)%T2m) THEN 
          kw             = kw + 1
          IF (IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
            zwagon(kw,1) = Varno%rh2m
          ELSE
            zwagon(kw,1) = Varno%rh
          ENDIF
          Hu = NINT(100._jprd * (EW(Message%Bodies(i)%Td) / EW(Message%Bodies(i)%T2m)))
          zwagon(kw,2)   = Message%Bodies(i)%NivPress
          zwagon(kw,3)   = rabso
          zwagon(kw,4)   = Hu
          zwagon(kw,5)   = Message%Bodies(i)%Flag

! --- calcul de l'humidite specifique
          IF (Message%Bodies(i)%NivPress /= rabso) THEN
            zdelta       = MAX(0._jprd,SIGN(1._jprd,RTT - Message%Bodies(i)%T2m)) ! O=eau  1= glace
            zes          = FOEW(Message%Bodies(i)%T2m,zdelta)
            zesop        = zes / Message%Bodies(i)%NivPress
            zqs          = FOQS(zesop)
            zq           = FOQS(Hu/100._jprd*zesop)
            zqeefh       = zqs * 0.14_jprd
            kw           = kw + 1
            zwagon(kw,1) = Varno%q
            zwagon(kw,2) = Message%Bodies(i)%NivPress
            zwagon(kw,3) = zqeefh
            zwagon(kw,4) = zq
            zwagon(kw,5) = Message%Bodies(i)%Flag
          ENDIF
        ENDIF
      ENDIF

! --- recuperation et controle de DD et FF
      IF(Message%Bodies(i)%dd /= rabso .AND. Message%Bodies(i)%ff /= rabso) THEN
        kw = kw + 1
        IF (IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
          zwagon(kw,1) = Varno%u10m
        ELSE
          zwagon(kw,1) =  Varno%u
        ENDIF
        zwagon(kw,2) = Message%Bodies(i)%NivPress
        zwagon(kw,3) = Message%Bodies(i)%ff
        zwagon(kw,4) = Message%Bodies(i)%dd
        zwagon(kw,5) = Message%Bodies(i)%Flag
        IF (Message%Bodies(i)%dd == 0._jprd .AND. Message%Bodies(i)%ff > 0._jprd) kw = kw - 1
      ENDIF
    ENDDO

    IF (kw - kw0 > 0) THEN
      zent(kobs,NCINLV) = kw - kw0
    ELSE
      kobs = kobs - 1
    ENDIF
  ENDIF

 
  IF (lhook) CALL Dr_Hook('POST_RADIOSONDAGE1',1,zhook_handle)

END SUBROUTINE Post_Radiosondage1


!**************************************************************************************************
! Subroutine/Function | Post_Radiodondage2 - EXPERIMENTAL no analysis flags can be returned in BDM
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : post-processing for Temp(Omm) data : driven by namelist variable 'TempSondOrTraj'
!                                                    and 'TempSondSplit' to get splitted vertical
!                                                    sounding according timeslots.
!                                                    - TempSondOrTraj = .TRUE.
!                                                    - TempSondSplit = .TRUE.
!--------------------------------------------------------------------------------------------------
! History : 
!**************************************************************************************************
SUBROUTINE Post_Radiosondage2(kobs,kw,Message,t_date,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  TYPE(TempOmm), INTENT(IN)                        :: Message
  REAL(KIND=jprd),DIMENSION(6),INTENT(IN)          :: t_date
  INTEGER,DIMENSION(6)                             :: t_date_level
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: i_slot, kw0, PreviousLevel, TimeOffset
  REAL(KIND=jprd)                                  :: Hu
  REAL(KIND=jprd)                                  :: zdelta, zes, zesop, zqs, zq, zqeefh
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
  TYPE(TDate)                                      :: LaunchDate,LevelDate,WindowBegin,SlotEnd

#include "fcttrmd.func.h"

=======
  REAL(KIND=jprd)                                  :: zhook_handle
  TYPE(TDate)                                      :: LaunchDate,LevelDate,WindowBegin,SlotEnd

>>>>>>> mf-CY46T1_bf.02
  IF (lhook) CALL Dr_Hook('POST_RADIOSONDAGE2',0,zhook_handle)
  

  IF (Message%Head%NbLevels > NbTempMaxLevels) THEN 
    WRITE(batout,'(A8," : nbniv (",I5,") > max (",I5,") ")') Message%Head%identifiant,Message%Head%NbLevels,NbTempMaxLevels
  ENDIF
    
  LaunchDate    = NewDate(INT(t_date(:)))
  WindowBegin   = TabSlots(1)
  PreviousLevel = 1

  LevelDate     = Adddate(LaunchDate,INT(Message%bodies(PreviousLevel)%DeltaTime,jpib))
  out : DO WHILE (DiffDate(LevelDate,WindowBegin) < 0)
    PreviousLevel = PreviousLevel + 1
    iterr(11)     = iterr(11) + 1
    IF (PreviousLevel > MIN(Message%Head%NbLevels,NbTempMaxLevels)) EXIT out
    LevelDate     = Adddate(LaunchDate,INT(Message%bodies(PreviousLevel)%DeltaTime,jpib))
  ENDDO out

  IF (PreviousLevel <= MIN(Message%Head%NbLevels,NbTempMaxLevels)) THEN
    slot_loop : DO i_slot=1, inbslot

      SlotEnd = TabSlots(i_slot+1)
      t_date_level = ReturnDateArray(AddDate(TabSlots(i_slot),DiffDate(SlotEnd,TabSlots(i_slot))/2_jpib))

      kobs = kobs + 1
      kw0 = kw

      zent(kobs,NCIOTP) = Message%Head%Typemessage
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = 1000 * Message%Head%Radiosonde + Message%Head%STypemessage
      zent(kobs,NCIDAT) = t_date_level(1)*10000+t_date_level(2)*100+t_date_level(3)
      zent(kobs,NCIETM) = t_date_level(4)*10000+t_date_level(5)*100+t_date_level(6)
      zent(kobs,NCILAT) = Message%Head%latitude  + Message%Bodies(PreviousLevel)%DeltaLat
      zent(kobs,NCILON) = Message%Head%longitude + Message%Bodies(PreviousLevel)%DeltaLon
      zent(kobs,NCIALT) = Message%Head%altitude
!      zent(kobs,NCIRLN) = SIGN(Message%Head%FcqInfo,Timeoffset)  + TimeOffset * 1000
      zent(kobs,NCIRLN) = Message%Head%FcqInfo
      zent(kobs,NCISTD) = Message%Head%ammendement       
      clsid(kobs)       = Message%Head%identifiant

! --- controle de la date du niveau si dans le timeslot
      level_loop : DO WHILE (DiffDate(LevelDate,SlotEnd) < 0)

        IF (Message%Head%Tmer /= rabso .AND. IBITS(NINT(Message%Bodies(PreviousLevel)%Flag),9,1) == 1) THEN
          kw = kw + 1
          zwagon(kw,1) = Varno%ts
          zwagon(kw,4) = Message%Head%Tmer
          zwagon(kw,5) = 10752
        ENDIF

        IF (Message%Bodies(PreviousLevel)%Geopo /= rabso) THEN
          kw             = kw + 1
          zwagon(kw,1)   = Varno%z
          zwagon(kw,2)   = Message%Bodies(PreviousLevel)%NivPress
          zwagon(kw,3)   = rabso
          zwagon(kw,4)   = Message%Bodies(PreviousLevel)%Geopo
          zwagon(kw,5)   = Message%Bodies(PreviousLevel)%Flag
        ENDIF

! --- recuperation et controle de T et TD
        IF (Message%Bodies(PreviousLevel)%T2m /= rabso .AND. & 
          & Message%Bodies(PreviousLevel)%T2m > 100._jprd ) THEN
          kw             = kw + 1
          IF (IBITS(NINT(Message%Bodies(PreviousLevel)%Flag),9,1) == 1) THEN
            zwagon(kw,1) = Varno%t2m
          ELSE
            zwagon(kw,1) = Varno%t
          ENDIF
          zwagon(kw,2)   = Message%Bodies(PreviousLevel)%NivPress
          zwagon(kw,3)   = rabso
          zwagon(kw,4)   = Message%Bodies(PreviousLevel)%T2m
          zwagon(kw,5)   = Message%Bodies(PreviousLevel)%Flag
        
! --- calcul de l'humidite a 2m
          IF (Message%Bodies(PreviousLevel)%Td /= rabso .AND. & 
            & Message%Bodies(PreviousLevel)%Td >  100._jprd .AND. & 
            & Message%Bodies(PreviousLevel)%Td <= Message%Bodies(PreviousLevel)%T2m) THEN
            kw             = kw + 1
            IF (IBITS(NINT(Message%Bodies(PreviousLevel)%Flag),9,1) == 1) THEN
              zwagon(kw,1) = Varno%rh2m
            ELSE
              zwagon(kw,1) = Varno%rh
            ENDIF
            Hu = NINT(100._jprd * (EW(Message%Bodies(PreviousLevel)%Td) / EW(Message%Bodies(PreviousLevel)%T2m)))
            zwagon(kw,2)   = Message%Bodies(PreviousLevel)%NivPress
            zwagon(kw,3)   = rabso
            zwagon(kw,4)   = Hu
            zwagon(kw,5)   = Message%Bodies(PreviousLevel)%Flag

! --- calcul de l'humidite specifique
            IF (Message%Bodies(PreviousLevel)%NivPress /= rabso) THEN
              zdelta       = MAX(0._jprd,SIGN(1._jprd,RTT - Message%Bodies(PreviousLevel)%T2m)) ! O=eau  1= glace
              zes          = FOEW(Message%Bodies(PreviousLevel)%T2m,zdelta)
              zesop        = zes / Message%Bodies(PreviousLevel)%NivPress
              zqs          = FOQS(zesop)
              zq           = FOQS(Hu/100._jprd*zesop)
              zqeefh       = zqs * 0.14_jprd
              kw           = kw + 1
              zwagon(kw,1) = Varno%q
              zwagon(kw,2) = Message%Bodies(PreviousLevel)%NivPress
              zwagon(kw,3) = zqeefh
              zwagon(kw,4) = zq
              zwagon(kw,5) = Message%Bodies(PreviousLevel)%Flag
            ENDIF
          ENDIF
        ENDIF

! --- recuperation et controle de DD et FF
        IF (Message%Bodies(PreviousLevel)%dd /= rabso .AND. Message%Bodies(PreviousLevel)%ff /= rabso) THEN
          kw = kw + 1
          IF (IBITS(NINT(Message%Bodies(PreviousLevel)%Flag),9,1) == 1) THEN
            zwagon(kw,1) = Varno%u10m
          ELSE
            zwagon(kw,1) = Varno%u
          ENDIF
          zwagon(kw,2) = Message%Bodies(PreviousLevel)%NivPress
          zwagon(kw,3) = Message%Bodies(PreviousLevel)%ff
          zwagon(kw,4) = Message%Bodies(PreviousLevel)%dd
          zwagon(kw,5) = Message%Bodies(PreviousLevel)%Flag
          IF (Message%Bodies(PreviousLevel)%dd == 0._jprd .AND. Message%Bodies(PreviousLevel)%ff > 0._jprd) kw = kw - 1
        ENDIF

        PreviousLevel = PreviousLevel + 1
        IF (PreviousLevel > MIN(Message%Head%NbLevels,NbTempMaxLevels)) EXIT level_loop
        LevelDate     = Adddate(LaunchDate,INT(Message%bodies(PreviousLevel)%DeltaTime,jpib))
      ENDDO level_loop

      IF (kw - kw0 > 0) THEN
        zent(kobs,NCINLV) = kw - kw0
      ELSE
        kobs = kobs - 1
      ENDIF
      IF (PreviousLevel > MIN(Message%Head%NbLevels,NbTempMaxLevels)) EXIT slot_loop
    ENDDO slot_loop
  ELSE
    iterr(3) = iterr(3) + 1
  ENDIF

  IF (lhook) CALL Dr_Hook('POST_RADIOSONDAGE2',1,zhook_handle)

END SUBROUTINE Post_Radiosondage2

!**************************************************************************************************
! Subroutine/Function | Post_Radiodondage3
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 15/02/2012
!--------------------------------------------------------------------------------------------------
! Description : post-processing for Temp(Omm) data : driven by namelist variable 'TempSondOrTraj'
!                                                    to get trajectory.
!                                                    - TempSondOrTraj = .FALSE.
!                                                    - TempSondSplit = N/A
!--------------------------------------------------------------------------------------------------
! History : 
!**************************************************************************************************
SUBROUTINE Post_Radiosondage3(kobs,kw,Message,t_date,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  TYPE(TempOmm), INTENT(IN)                        :: Message
  REAL(KIND=jprd),DIMENSION(6),INTENT(IN)          :: t_date
  INTEGER,DIMENSION(6)                             :: t_date_level
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: i,kw0
!  INTEGER(KIND=jpib)                               :: idateSond
  REAL(KIND=jprd)                                  :: Hu
  REAL(KIND=jprd)                                  :: zdelta, zes, zesop, zqs, zq, zqeefh
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
  TYPE(TDate)                                      :: datum

#include "fcttrmd.func.h"

=======
  REAL(KIND=jprd)                                  :: zhook_handle
  TYPE(TDate)                                      :: datum

>>>>>>> mf-CY46T1_bf.02
  IF (lhook) CALL Dr_Hook('POST_RADIOSONDAGE3',0,zhook_handle)
  

    IF (Message%Head%NbLevels > NbTempMaxLevels) THEN
      WRITE(batout,'(A8," : nbniv (",I5,") > max (",I5,") ")') Message%Head%identifiant,Message%Head%NbLevels,NbTempMaxLevels
    ENDIF

!FGFG
!      print *, "on va couper le profil par timeslot pour ",Message%Head%identifiant
!      idateSond = Message%Head%Date * 1000000 + Message%Head%Heure
!      print *,"date de lache de ballon = ",idateSond 
!FGFG

    DO i=1,MIN(Message%Head%NbLevels,NbTempMaxLevels)

      t_date_level = ReturnDateArray(Adddate(NewDate(INT(t_date(:))),INT(Message%bodies(i)%DeltaTime,jpib)))
      IF (.NOT.(VerifDate(t_date_level(1:6),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

      kobs = kobs + 1
      kw0 = kw

      zent(kobs,NCIOTP) = Message%Head%Typemessage
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = 1000 * Message%Head%Radiosonde + Message%Head%STypemessage
      zent(kobs,NCIDAT) = t_date_level(1)*10000+t_date_level(2)*100+t_date_level(3)
      zent(kobs,NCIETM) = t_date_level(4)*10000+t_date_level(5)*100+t_date_level(6)
      zent(kobs,NCILAT) = Message%Head%latitude + Message%bodies(i)%DeltaLat
      zent(kobs,NCILON) = Message%Head%longitude + Message%bodies(i)%DeltaLon
      zent(kobs,NCIALT) = Message%Head%altitude
      zent(kobs,NCIRLN) = Message%Head%FcqInfo                     
      zent(kobs,NCISTD) = Message%Head%ammendement
      clsid(kobs)       = Message%Head%identifiant

      IF (Message%Head%Tmer /= rabso .AND. IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
        kw = kw + 1
        zwagon(kw,1) = Varno%ts
        zwagon(kw,4) = Message%Head%Tmer
        zwagon(kw,5) = 10752
      ENDIF

      IF (Message%Bodies(i)%Geopo /= rabso) THEN
        kw             = kw + 1
        zwagon(kw,1)   = Varno%z
        zwagon(kw,2)   = Message%Bodies(i)%NivPress
        zwagon(kw,3)   = rabso
        zwagon(kw,4)   = Message%Bodies(i)%Geopo
        zwagon(kw,5)   = Message%Bodies(i)%Flag
      ENDIF

! --- recuperation et controle de T et TD
      IF (Message%Bodies(i)%T2m /= rabso .AND. & 
        & Message%Bodies(i)%T2m >  100._jprd ) THEN
        kw             = kw + 1
        IF (IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
          zwagon(kw,1) = Varno%t2m
        ELSE
          zwagon(kw,1) = Varno%t
        ENDIF
        zwagon(kw,2)   = Message%Bodies(i)%NivPress
        zwagon(kw,3)   = rabso
        zwagon(kw,4)   = Message%Bodies(i)%T2m
        zwagon(kw,5)   = Message%Bodies(i)%Flag

! --- calcul de l'humidite a 2m
        IF (Message%Bodies(i)%Td /= rabso   .AND. & 
          & Message%Bodies(i)%Td >  100._jprd .AND. & 
          & Message%Bodies(i)%Td <= Message%Bodies(i)%T2m) THEN 
          kw             = kw + 1
          IF (IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
            zwagon(kw,1) = Varno%rh2m
          ELSE
            zwagon(kw,1) = Varno%rh
          ENDIF
          Hu = NINT(100._jprd * (EW(Message%Bodies(i)%Td) / EW(Message%Bodies(i)%T2m)))
          zwagon(kw,2)   = Message%Bodies(i)%NivPress
          zwagon(kw,3)   = rabso
          zwagon(kw,4)   = Hu
          zwagon(kw,5)   = Message%Bodies(i)%Flag

! --- calcul de l'humidite specifique
          IF (Message%Bodies(i)%NivPress /= rabso) THEN
            zdelta       = MAX(0._jprd,SIGN(1._jprd,RTT - Message%Bodies(i)%T2m)) ! O=eau  1= glace
            zes          = FOEW(Message%Bodies(i)%T2m,zdelta)
            zesop        = zes / Message%Bodies(i)%NivPress
            zqs          = FOQS(zesop)
            zq           = FOQS(Hu/100._jprd*zesop)
            zqeefh       = zqs * 0.14_jprd
            kw           = kw + 1
            zwagon(kw,1) = Varno%q
            zwagon(kw,2) = Message%Bodies(i)%NivPress
            zwagon(kw,3) = zqeefh
            zwagon(kw,4) = zq
            zwagon(kw,5) = Message%Bodies(i)%Flag
          ENDIF
        ENDIF
      ENDIF

! --- recuperation et controle de DD et FF
      IF (Message%Bodies(i)%dd /= rabso .AND. Message%Bodies(i)%ff /= rabso) THEN
        kw = kw + 1
        IF (IBITS(NINT(Message%Bodies(i)%Flag),9,1) == 1) THEN
          zwagon(kw,1) = Varno%u10m
        ELSE
          zwagon(kw,1) = Varno%u
        ENDIF
        zwagon(kw,2) = Message%Bodies(i)%NivPress
        zwagon(kw,3) = Message%Bodies(i)%ff
        zwagon(kw,4) = Message%Bodies(i)%dd
        zwagon(kw,5) = Message%Bodies(i)%Flag
        IF (Message%Bodies(i)%dd == 0._jprd .AND. Message%Bodies(i)%ff > 0._jprd) kw = kw - 1
      ENDIF

      IF (kw - kw0 > 0) THEN
        zent(kobs,NCINLV) = kw - kw0
      ELSE
        kobs = kobs - 1
      ENDIF
    ENDDO

  IF (lhook) CALL Dr_Hook('POST_RADIOSONDAGE3',1,zhook_handle)

END SUBROUTINE Post_Radiosondage3


!**************************************************************************************************
! Subroutine/Function | Metar
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 22/06/2012
!--------------------------------------------------------------------------------------------------
! Description : Metar data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Metar(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: iobs0, j, inddate, iden_len, i_TypeSta
  INTEGER(KIND=jpim)                               :: i_ammend, i_cod,dd
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprd)                                  :: vlat,vlon,valt,T2m, Td,ff,Hu
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8) :: s_ident

  IF (lhook) CALL Dr_Hook('METAR',0,zhook_handle)

  DO j=0, ksup(6)-1

    iobs0     = kobs

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF


! --- recuperation et controle de l'altitude
    valt = rabso
    IF (values(j*kel+tconfig%iindice(007001)) /= rabsi) THEN
      valt = values(j*kel+tconfig%iindice(007001))
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001063) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001063))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001063)))/1000)(1:MIN(iden_len,8))
    ENDIF

! --- recuperation du type de station
    i_TypeSta = 3
    i_cod = 11
    IF (values(j*kel+tconfig%iindice(002001)) /= rabsi) THEN
      i_TypeSta = NINT(values(j*kel+tconfig%iindice(002001)))
      IF (i_TypeSta == 0) i_cod = 14
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

!    zent(kobs,NCIOTP) = 1
!    zent(kobs,NCIRFL) = 11111
!    zent(kobs,NCIOCH) = 1000 * i_TypeSta + i_cod
!    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
!    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
!    zent(kobs,NCILAT) = vlat
!    zent(kobs,NCILON) = vlon
!    zent(kobs,NCIALT) = valt
!    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

!FGFG

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012001))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012001))
!      kw = kw + 1
!      zwagon(kw,1) = 39
!      zwagon(kw,2) = Pres
!      zwagon(kw,3) = rabso
!      zwagon(kw,4) = T2m
!      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(012003))/=rabsi) THEN
      Td  = values(j*kel+tconfig%iindice(012003))
    ENDIF


! --- calcul de l'humidite a 2m
    Hu = nabso
<<<<<<< HEAD
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
=======
    IF ( T2m /= rabso .AND. Td /= rabso .AND. Td <= T2m) THEN
>>>>>>> mf-CY46T1_bf.02
      Hu = NINT(100._jprd * (EW(Td) / EW(T2m)))
!      kw = kw + 1
!      zwagon(kw,1) = 58
!      zwagon(kw,2) = Pres
!      zwagon(kw,3) = rabso
!      zwagon(kw,4) = Hu
!      zwagon(kw,5) = 2048
! --- calcul de l'humidite specifique
!      IF ( Pres /= rabso) THEN
!        zdelta = MAX(0._jprd,SIGN(1._jprd,RTT - T2m)) ! O=eau  1= glace
!        zes    = FOEW(T2m,zdelta)
!        zesop  = zes / Pres
!        zqs    = FOQS(zesop)
!        zq     = FOQS(Hu/100._jprd*zesop)
!        zqeefh = zqs * 0.10_jprd
!        kw = kw + 1
!        zwagon(kw,1) = 7
!        zwagon(kw,2) = Pres
!        zwagon(kw,3) = zqeefh
!        zwagon(kw,4) = zq
!        zwagon(kw,5) = 2048
!      ENDIF
    ENDIF

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
    IF(values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = NINT(values(j*kel+tconfig%iindice(011001)))
      ff = values(j*kel+tconfig%iindice(011002))
!      kw = kw + 1
!      zwagon(kw,1) = 41
!      zwagon(kw,2) = Pres
!      zwagon(kw,3) = ff
!      zwagon(kw,4) = dd
!      zwagon(kw,5) = 2048
    ENDIF

  print *, "OACI     = ", s_ident
  print *, "Type sta = ", i_TypeSta
  print *, "Alt      = ", valt
  print *, "Date - H = ", t_date(:)
  print *, "Lat  Lon = ",vlat,vlon
  print *, "T2m Td H = ",T2m,Td,Hu
  print *, "DD FF    = ",dd,ff
  print *, "NbSubset = ", ksup(6)
  print *, ""
!FGFG

  ENDDO
  IF (lhook) CALL Dr_Hook('METAR',1,zhook_handle)

END SUBROUTINE Metar

!**************************************************************************************************
! Subroutine/Function | Gmi
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 17/04/2015
!--------------------------------------------------------------------------------------------------
! Description : decoding softxare for GPM-GMI observational data
!--------------------------------------------------------------------------------------------------
! History :
!           23/02/2016 F. Guillaume      : hold the sequence descriptor 340012
!**************************************************************************************************
SUBROUTINE Gmi(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(kind=jpim), INTENT(IN)    :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)  :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                :: j, jc, iobs0,inddate, sensor
  INTEGER(KIND=jpim)                :: ifov,iscl,num_sat,start_channel,cmpt_channels
  INTEGER(KIND=jpib)                :: kw0
  REAL(KIND=jprd)                   :: vlat, vlon, valt
<<<<<<< HEAD
  REAL(KIND=jprb)                   :: zhook_handle
=======
  REAL(KIND=jprd)                   :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('GMI',0,zhook_handle)

  iobs0 = kobs

    DO j=0,ksup(6)-1

! --- recuperation et test du SID
      IF (values(j*kel+tconfig%iindice(001007)) /= rabsi) THEN
        num_sat = NINT(values(j*kel+tconfig%iindice(001007)))
        CALL PrintSelect(ts_gmi(num_sat)%t_select,num_sat)
      ELSE
        iterr(1) = iterr(1) + 1
        CYCLE
      ENDIF

! --- recuperation du sensor et traitement
      IF (values(j*kel+tconfig%iindice(002019)) /= rabsi) THEN
        sensor = NINT(values(j*kel+tconfig%iindice(002019)))
        SELECT CASE (ts_gmi(num_sat)%t_satsens%ModSensor)
        CASE (-1)
        CASE (-9)
          iterr(6) = iterr(6) + 1
          CYCLE
        CASE DEFAULT
          CALL PrintSelect(ts_gmi(num_sat)%t_satsens,num_sat,sensor)
          sensor = ts_gmi(num_sat)%t_satsens%ModSensor
        END SELECT
      ELSE
        iterr(6) = iterr(6) + 1
        CYCLE
      ENDIF

! --- recuperation du Field Of View et Scanline Number
      IF (values(j*kel+tconfig%iindice(005233)) /= rabsi .AND. values(j*kel+tconfig%iindice(005041)) /= rabsi) THEN
        ifov = NINT(values(j*kel+tconfig%iindice(005233)))
        iscl = NINT(values(j*kel+tconfig%iindice(005041)))
      ELSE
        iterr(4) = iterr(4) + 1
        CYCLE
      ENDIF

! selection des observations en FOV et SCANLINE
      SELECT CASE (ktdlst(1))
      CASE (350253)
        start_channel = 0
        IF (.NOT.(SelSclAndFov(iscl,ifov,ts_gmi(num_sat)%t_select))) THEN
          CYCLE
        ENDIF
      CASE (350252)
        start_channel = 9
        IF (.NOT.(SelSclAndFov(iscl,ifov,ts_gmi(num_sat)%t_select))) THEN
          CYCLE
        ENDIF
      CASE (340012)
        start_channel = 0
        IF (values(j*kel+tconfig%iindice(031001)) == 4) start_channel = 9
        IF (.NOT.(SelSclAndFov(iscl,ifov,ts_gmi(num_sat)%t_select))) THEN
          CYCLE
        ENDIF
      END SELECT

! --- recuperation et controle lat/lon
      vlat = values(j*kel+tconfig%iindice(005001))
      vlon = values(j*kel+tconfig%iindice(006001))
      IF (ABS(vlat) > 90. .OR. abs(vlon) > 180.) THEN
        iterr(5) = iterr(5) + 1
        CYCLE
      ENDIF

! --- recuperation et controle de la date
      inddate = tconfig%iindice(004001)
      IF (.NOT.(VerifDate(INT(values(j*kel+inddate:j*kel+inddate+5)),TabSlots))) THEN
        iterr(3) = iterr(3) + 1
        CYCLE
      ENDIF

! recuperation altitude satellite
      IF (values(j*kel+tconfig%iindice(007002)) /= rabsi) THEN
        valt = values(j*kel+tconfig%iindice(007002))
      ELSE
        iterr(10) = iterr(10) + 1
        CYCLE
      ENDIF

! contrôle satellite zenith angle
      IF (values(j*kel+tconfig%iindice(007024)) == rabsi) THEN
        iterr(11) = iterr(11) + 1
        CYCLE
      ENDIF

      kobs = kobs + 1

      zent(kobs,NCIOTP) = NSATEM
      zent(kobs,NCIRFL) = 11111
      zent(kobs,NCIOCH) = NGTHRB
      WRITE(clsid(kobs),'(5x,i3.3)') num_sat ! identite satellite
      zent(kobs,NCIDAT) = values(j*kel+inddate)*10000+values(j*kel+inddate+1)*100+values(j*kel+inddate+2)
      zent(kobs,NCIETM) = values(j*kel+inddate+3)*10000+values(j*kel+inddate+4)*100+values(j*kel+inddate+5)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIALT) = valt
      zent(kobs,NCISTD) = ksec1(5)                  ! numero d'amendement
      zent(kobs,NCIRLN) = ktdlst(1)                 ! type de codage bufr

      zentsup(kobs,1)   = sensor                    ! type de capteur 519 dans BUFR, 71 pour CEP
      zentsup(kobs,2)   = iscl                      ! scan line
      zentsup(kobs,3)   = ifov                      ! fov
      zentsup(kobs,6)   = values(j*kel+tconfig%iindice(007024)) ! satellite zenith angle

      kw0 = 0

      IF (ktdlst(1) == 340012) THEN
        cmpt_channels = NINT(values(j*kel+tconfig%iindice(031001)))-1
      ELSE
        cmpt_channels = tconfig%icheck(1) - 1
      ENDIF

      DO jc=0,cmpt_channels
        SELECT CASE (ktdlst(1))
        CASE (350253)
          IF (values(j*kel+tconfig%iindice(012063)+jc*7) == rabsi .OR. &
            & .NOT. SelChannels(jc+1,ts_gmi(num_sat)%t_select) .OR. &
            & values(j*kel+tconfig%iindice(040211)+jc*7) /= 0_jprd) CYCLE
        CASE (350252)
          IF (values(j*kel+tconfig%iindice(012063)+jc*7) == rabsi .OR. &
            & .NOT. SelChannels(jc+1,ts_gmi(num_sat)%t_select) .OR. &
            & values(j*kel+tconfig%iindice(040211)+jc*7) /= 0_jprd) CYCLE
        CASE (340012)
          IF (values(j*kel+tconfig%iindice(012063)+jc*7) == rabsi .OR. &
            & .NOT. SelChannels(jc+1,ts_gmi(num_sat)%t_select) .OR. &
            & values(j*kel+tconfig%iindice(040211)+jc*7) /= 0_jprd) CYCLE
        END SELECT

        kw0                = kw0 + 1
        zwagon((kw0+kw),1) = Varno%rawbt
        zwagon((kw0+kw),2) = jc + 1 + start_channel                      ! numero de canal
!        zwagon((kw0+kw),3) = values(j*kel+tconfig%iindice(002153)+jc*7) ! channel centre frequency
        zwagon((kw0+kw),4) = values(j*kel+tconfig%iindice(012063)+jc*7) ! temperatures de brillance
        zwagon((kw0+kw),5) = 2063
!        zwagon((kw0+kw),6) = values(j*kel+tconfig%iindice(002104)+jc*7) ! antenna polarization
      ENDDO

! il faut au moins un niveau correct pour valider l'observation
      IF (kw0 == 0) THEN
        kobs     = kobs - 1
        iterr(7) = iterr(7) + 1
      ELSE
        kw                = kw + kw0
        zent(kobs,NCINLV) = kw0
      ENDIF

    ENDDO

IF (lhook) CALL Dr_Hook('Gmi',1,zhook_handle)

END SUBROUTINE Gmi

!**************************************************************************************************
! Subroutine/Function | DriftBuoy
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 11/05/2015
!--------------------------------------------------------------------------------------------------
! Description : Drifting Buoy data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History : 
!**************************************************************************************************
SUBROUTINE DriftBuoy(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: statid, i_TypeSta, jump1
  INTEGER(KIND=jpim)                               :: i_ammend
<<<<<<< HEAD
  INTEGER(KIND=jpim)                               :: i_Prescd
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Tmer, Pres, Pmer, dd, ff
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Tmer, Pres, Pmer, dd, ff
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('DRIFTBUOY',0,zhook_handle)

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    jump1 = 0
    IF (NINT(values(j*kel+tconfig%iindice(031000))) /=0) THEN
      jump1 = 5 + NINT(values(j*kel+tconfig%iindice(031001)))*3
    ENDIF
    
! --- recuperation identifiant
    IF (values(j*kel+tconfig%iindice(001087)) /= rabsi) THEN
      statid = NINT(values(j*kel+tconfig%iindice(001087)))
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF

! --- recuperation du type de station n'existe plus 
    i_TypeSta = 3

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF
      
! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0  = kw
    
    zent(kobs,NCIOTP) = NDRIBU
    zent(kobs,NCIRFL) = 11111
<<<<<<< HEAD
    zent(kobs,NCIOCH) = NBUOYD
=======
    zent(kobs,NCIOCH) = NDRBCD
>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(1x,i7.7)') statid ! identifiant bouee
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de la pression et de la pmer
    Pres = rabso
    Pmer = rabso
    i_Prescd = 0
    IF (values(j*kel+tconfig%iindice(010004)+jump1) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(010004)+jump1)
      i_Prescd = 1
      kw = kw + 1
<<<<<<< HEAD
      zwagon(kw,1) = Varno%Ps
      zwagon(kw,2) = 0.0
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Pres
      zwagon(kw,5) = 4096
      kw = kw + 1
=======
>>>>>>> mf-CY46T1_bf.02
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ELSE IF (values(j*kel+tconfig%iindice(010051)+jump1) /= rabsi) THEN
      Pmer = values(j*kel+tconfig%iindice(010051)+jump1)
      Pres = -Pmer
      i_Prescd = 0
      kw = kw + 1
<<<<<<< HEAD
      zwagon(kw,1) = Varno%Ps
      zwagon(kw,2) = 0.0
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Pmer
      zwagon(kw,5) = 4096
      kw = kw + 1
=======
>>>>>>> mf-CY46T1_bf.02
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ENDIF

    zent(kobs,NCISTD) = i_ammend + i_Prescd*100000       ! numero d'amendement

! --- recuperation et controle de Tmer
    Tmer = rabso
    IF (values(j*kel+tconfig%iindice(022043)) /= rabsi) THEN
      Tmer = values(j*kel+tconfig%iindice(022043))
      kw = kw + 1
      zwagon(kw,1) = Varno%ts
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Tmer
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de T
    IF (NINT(values(j*kel+tconfig%iindice(010051)+jump1+1)) == 1) THEN  ! position par rapport a Pmer
      T2m = rabso
      IF (values(j*kel+tconfig%iindice(012101)+jump1) /= rabsi) THEN
        T2m = values(j*kel+tconfig%iindice(012101)+jump1)
        kw = kw + 1
        zwagon(kw,1) = Varno%t2m
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = T2m
        zwagon(kw,5) = 2048
      ENDIF
      jump1 = jump1 + 2
    ENDIF

! --- recuperation et controle de DD et FF
    IF (NINT(values(j*kel+tconfig%iindice(010051)+jump1+2)) == 1) THEN  ! position par rapport a Pmer
      dd = rabso
      ff = rabso
      IF (values(j*kel+tconfig%iindice(011001)+jump1) /= rabsi .AND. values(j*kel+tconfig%iindice(011002)+jump1) /= rabsi) THEN
        dd = values(j*kel+tconfig%iindice(011001)+jump1)
        ff = values(j*kel+tconfig%iindice(011002)+jump1)
        kw = kw + 1
        zwagon(kw,1) = Varno%u10m
        zwagon(kw,2) = Pres
        zwagon(kw,3) = ff
        zwagon(kw,4) = dd
        zwagon(kw,5) = 2048
        IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
      ENDIF
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF
      
  ENDDO

  IF (lhook) CALL Dr_Hook('DRIFTBUOY',1,zhook_handle)

END SUBROUTINE DriftBuoy

!**************************************************************************************************
! Subroutine/Function | moored
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 11/05/2015
!--------------------------------------------------------------------------------------------------
! Description : Moored Buoy data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History : 
!**************************************************************************************************
SUBROUTINE Moored(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: statid, i_TypeSta
  INTEGER(KIND=jpim)                               :: i_ammend, Hu
<<<<<<< HEAD
  INTEGER(KIND=jpim)                               :: i_Prescd
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Tmer, Pres, Pmer, dd, ff
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Tmer, Pres, Pmer, dd, ff
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

  IF (lhook) CALL Dr_Hook('MOORED',0,zhook_handle)

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- recuperation identifiant
    IF (values(j*kel+tconfig%iindice(001087)) /= rabsi) THEN
      statid = NINT(values(j*kel+tconfig%iindice(001087)))
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF

! --- recuperation du type de station
    i_TypeSta = 3

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF
      
! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    kobs = kobs + 1
    iw0  = kw
    
    zent(kobs,NCIOTP) = NDRIBU
    zent(kobs,NCIRFL) = 11111
<<<<<<< HEAD
    zent(kobs,NCIOCH) = NBUOYM
=======
    zent(kobs,NCIOCH) = NDRBCD
>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(1x,i7.7)') statid ! identifiant bouee
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de la pression et de la pmer
    Pres = rabso
    Pmer = rabso
    i_Prescd = 0
    IF (values(j*kel+tconfig%iindice(010004)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(010004))
      i_Prescd = 1
      kw = kw + 1
<<<<<<< HEAD
      zwagon(kw,1) = Varno%Ps
      zwagon(kw,2) = 0.0
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Pres
      zwagon(kw,5) = 4096
      kw = kw + 1
=======
>>>>>>> mf-CY46T1_bf.02
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ELSE IF (values(j*kel+tconfig%iindice(010051)) /= rabsi) THEN
      Pmer = values(j*kel+tconfig%iindice(010051))
      Pres = -Pmer
      i_Prescd = 0
      kw = kw + 1
<<<<<<< HEAD
      zwagon(kw,1) = Varno%Ps
      zwagon(kw,2) = 0.0
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Pmer
      zwagon(kw,5) = 4096
      kw = kw + 1
=======
>>>>>>> mf-CY46T1_bf.02
      zwagon(kw,1) = Varno%z
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ENDIF

    zent(kobs,NCISTD) = i_ammend + i_Prescd*100000       ! numero d'amendement

! --- recuperation et controle de Tmer
    Tmer = rabso
    IF (values(j*kel+tconfig%iindice(022049)) /= rabsi) THEN
      Tmer = values(j*kel+tconfig%iindice(022049))
      kw = kw + 1
      zwagon(kw,1) = Varno%ts
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Tmer
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012101)) /= rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012101))
      kw = kw + 1
      zwagon(kw,1) = Varno%t2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(012103)) /= rabsi) THEN
      Td = values(j*kel+tconfig%iindice(012103))
    ENDIF

! --- calcul de l'humidite a 2m
    Hu = nabso
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
      Hu = NINT(100. * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = Varno%td2m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de DD et FF
    dd = rabso
    ff = rabso
    IF (values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011001))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = Varno%u10m
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = 2048
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF
      
  ENDDO

  IF (lhook) CALL Dr_Hook('MOORED',1,zhook_handle)

END SUBROUTINE Moored

!**************************************************************************************************
! Subroutine/Function | amdaromm
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 11/05/2017
!--------------------------------------------------------------------------------------------------
! Description : amdaromm data Bufr to bator converter TO BE FINALISED
!--------------------------------------------------------------------------------------------------
! History :    311005, 311010?
!**************************************************************************************************
SUBROUTINE amdaromm(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i, NbMess
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_navi_system, iden_len, iflag
  INTEGER(KIND=jpim)                               :: i_ammend, Hu, ichar0
  INTEGER(KIND=jpim)                               :: iindice_031000
  REAL(KIND=jprd)                                  :: vlat, vlon, T, Td, Pres, dd, ff, Hmr
<<<<<<< HEAD
  REAL(KIND=jprb)                                  :: zhook_handle
=======
  REAL(KIND=jprd)                                  :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  CHARACTER(LEN=8)                                 :: s_ident

  IF (lhook) CALL Dr_Hook('AMDAROMM',0,zhook_handle)

  iobs0 = kobs
  iw0   = kw

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- controle lat/lon OK
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date  A TESTER avec 311010 & 311005
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
<<<<<<< HEAD
    t_date(1:6) = values(j*kel+inddate:j*kel+inddate+5*tconfig%ioffset(1):tconfig%ioffset(1))
    IF (t_date(6) == rabsi) t_date(6) = 0
=======
    if (tconfig%ictrlcodage(1) == 311001) then
      t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4*tconfig%ioffset(1):tconfig%ioffset(1))
    else
      t_date(1:6) = values(j*kel+inddate:j*kel+inddate+5*tconfig%ioffset(1):tconfig%ioffset(1))
      IF (t_date(6) == rabsi) t_date(6) = 0
    endif
>>>>>>> mf-CY46T1_bf.02
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation phase de vol 008004 or 008009    A TESTER
    IF (tconfig%iindice(008004) /= -1) then
      i_phase_vol = 7
      IF (values(j*kel+tconfig%iindice(008004)) /= rabsi) THEN
        SELECT CASE (NINT(values(j*kel+tconfig%iindice(008004))))
        CASE (2:6)
          i_phase_vol = NINT(values(j*kel+tconfig%iindice(008004)))
        END SELECT
      ENDIF
    ELSE
      i_phase_vol = 15
      IF (values(j*kel+tconfig%iindice(008009)) /= rabsi) THEN
        i_phase_vol = NINT(values(j*kel+tconfig%iindice(008009)))
      ENDIF
    ENDIF

! --- recuperation systeme de navigation INFO MANQUANTE 
    i_navi_system = 7
!    IF (values(j*kel+tconfig%iindice(002061)) /= rabsi) THEN
!      i_navi_system = NINT(values(j*kel+tconfig%iindice(002061)))
!    ENDIF

! --- recuperation identifiant OK
    s_ident = ""
<<<<<<< HEAD
    IF (tconfig%iindice(001008) /= rabsi) THEN
=======
    IF (tconfig%iindice(001008) /= -1) THEN
>>>>>>> mf-CY46T1_bf.02
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001008))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001008)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF
    IF (LEN(TRIM(s_ident)) == 0 .and. tconfig%iindice(001006) /= -1) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001006))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000)(1:MIN(iden_len,8))
      ichar0 = index(s_ident,ACHAR(0))
      IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

    NbMess = 1
    iindice_031000 = tconfig%iindice(031000)
    IF (tconfig%iindice(031001) /= -1) THEN
      iindice_031000 = tconfig%iindice(031001)
      NbMess = NINT(values(j*kel+tconfig%iindice(031001)))
    ENDIF

    DO i=1,NbMess


! --- recuperation et controle de l'altitude (flight level)  A TESTER (flag)
      Pres = rabso
      IF (values(j*kel+tconfig%iindice(007010)+(i-1)*tconfig%ioffset(2)) /= rabsi) THEN
        Pres = values(j*kel+tconfig%iindice(007010)+(i-1)*tconfig%ioffset(2))
        iflag = 4096
      ELSE
        iterr(10) = iterr(10) + 1
        CYCLE
      ENDIF

! --- controle lat/lon OK for template 311009
    vlat = values(j*kel+tconfig%iindice(005001)+(i-1)*tconfig%ioffset(3))
    vlon = values(j*kel+tconfig%iindice(006001)+(i-1)*tconfig%ioffset(3))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

      kobs = kobs + 1
!      iw0   = kw

      zent(kobs,NCIOTP) = NAIREP
      zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + NAMDAR
<<<<<<< HEAD
      IF (ksec1(7) == 142) THEN
        zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + 141
      ELSE
        zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + ksec1(7)
      ENDIF
=======
>>>>>>> mf-CY46T1_bf.02
      zent(kobs,NCIRFL) = 11111
      clsid(kobs)(1:8) = ADJUSTL(s_ident)
      zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
      zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
      zent(kobs,NCILAT) = vlat
      zent(kobs,NCILON) = vlon
      zent(kobs,NCIALT) = Pres
      zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
      zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de T et TD
      T  = rabso
      Td = rabso
      IF (values(j*kel+tconfig%iindice(012101)+(i-1)*tconfig%ioffset(2))/=rabsi) THEN
        T = values(j*kel+tconfig%iindice(012101)+(i-1)*tconfig%ioffset(2))
        kw = kw + 1
        zwagon(kw,1) = Varno%t
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = T
        zwagon(kw,5) = iflag
      ENDIF
      IF (tconfig%iindice(012103) /= -1) THEN
        IF(iindice_031000 /=-1 .AND. NINT(values(iindice_031000)) >=1 &
          & .AND. values(j*kel+tconfig%iindice(012103)+(i-1)*tconfig%ioffset(2)) /= rabsi) THEN
          Td = values(j*kel+tconfig%iindice(012103)+(i-1)*tconfig%ioffset(2))
        ENDIF
        IF(iindice_031000 ==-1 .AND. values(j*kel+tconfig%iindice(012103)) /= rabsi) THEN
          Td = values(j*kel+tconfig%iindice(012103))
        ENDIF
      ENDIF

! --- calcul de l'humidite relative
      Hu = nabso
<<<<<<< HEAD
      IF ( (T /= rabso .AND. T > 100._jprd ) .AND. & 
         & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T) THEN 
=======
      IF ( T /= rabso .AND. Td /= rabso .AND. Td <= T) THEN
>>>>>>> mf-CY46T1_bf.02
        Hu = NINT(100. * (EW(Td) / EW(T)))
        kw = kw + 1
        zwagon(kw,1) = Varno%rh
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Hu
        zwagon(kw,5) = iflag
      ENDIF

! --- resuperation du rapport de melange
      IF (tconfig%iindice(013002) /= -1) THEN
        IF (values(j*kel+tconfig%iindice(013002)+(i-1)*tconfig%ioffset(2))/=rabsi) THEN
          Hmr = values(j*kel+tconfig%iindice(013002)+(i-1)*tconfig%ioffset(2))
          kw = kw + 1
          zwagon(kw,1) = Varno%humidity_mixing_ratio
          zwagon(kw,2) = Pres
          zwagon(kw,3) = rabso
          zwagon(kw,4) = Hmr
          zwagon(kw,5) = iflag
        ENDIF
      ENDIF

! --- recuperation et controle de DD et FF
      dd = nabso
      ff = rabso
      IF(values(j*kel+tconfig%iindice(011001)+(i-1)*tconfig%ioffset(2)) /= rabsi .AND. &
        & values(j*kel+tconfig%iindice(011002)+(i-1)*tconfig%ioffset(2)) /= rabsi) THEN
        dd = NINT(values(j*kel+tconfig%iindice(011001)+(i-1)*tconfig%ioffset(2)))
        ff = values(j*kel+tconfig%iindice(011002)+(i-1)*tconfig%ioffset(2))
        kw = kw + 1
        zwagon(kw,1) = Varno%u
        zwagon(kw,2) = Pres
        zwagon(kw,3) = ff
        zwagon(kw,4) = dd
        zwagon(kw,5) = iflag
      ENDIF

      ZENT(kobs,NCINLV) = kw - iw0
      IF (iw0 == kw) THEN
        iterr(7) = iterr(7) + 1
        kobs = kobs - 1
      ENDIF
    ENDDO
  ENDDO

  IF (lhook) CALL Dr_Hook('AMDAROMM',1,zhook_handle)

END SUBROUTINE amdaromm

<<<<<<< HEAD
#ifdef OLDBUFR
!**************************************************************************************************
! Subroutine/Function | Synop_old
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 09/05/2016
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307005
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************

SUBROUTINE Synop_old(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN)              :: TabSlots
=======
#ifdef HIRLAM
!**************************************************************************************************
! Subroutine/Function | temptac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 05/05/2016
!--------------------------------------------------------------------------------------------------
! Description : temp (309007)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE TempTac(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
>>>>>>> mf-CY46T1_bf.02
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
<<<<<<< HEAD
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(1,2)                :: jump
  REAL(KIND=jprb)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_OLD',0,zhook_handle)

! - boucle sur les subsets
  DO j=0, ksup(6)-1

    iobs0  = kobs
    iw0    = kw
    l_ship = .FALSE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    iter_rr   = tconfig%icheck(1)

! - remapage des descripteurs
    tconfig%iindice(007030) = tconfig%iindice(007001)
    tconfig%iindice(012101) = tconfig%iindice(012004)
    tconfig%iindice(012103) = tconfig%iindice(012006)
    tconfig%iindice(022043) = tconfig%iindice(022042)
    tconfig%iindice(011001) = tconfig%iindice(011011)
    tconfig%iindice(011002) = tconfig%iindice(011012)

! - appel de la subroutine de decodage principal
    CALL Synop(kobs,kw,kel,tconfig,iterr,j,0,0,0,0,0,iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_OLD',1,zhook_handle)

END SUBROUTINE Synop_old

!**************************************************************************************************
! Subroutine/Function | buoy_old
=======
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('TempTac',0,zhook_handle)

  IdRadiosonde       = 255
  TypeMessage        = 5
  SousTypeMessage    = (/35,36,37/)
  Vertical_Unit_Flag = 11

! - remapage des descripteurs
    tconfig%iindice(007030) = tconfig%iindice(007001)
    tconfig%iindice(012101) = tconfig%iindice(012001)
    tconfig%iindice(012103) = tconfig%iindice(012003)
    tconfig%iindice(031002) = tconfig%iindice(031001)

  CALL RadiosondageTac(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('TempTac',1,zhook_handle)

END SUBROUTINE TempTac

!**************************************************************************************************
! Subroutine/Function | tempstac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 05/05/2016
!--------------------------------------------------------------------------------------------------
! Description : temp (309196)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE TempsTac(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('TempsTac',0,zhook_handle)

  IdRadiosonde       = 255
  TypeMessage        = 5
  SousTypeMessage    = (/35,36,37/)
  Vertical_Unit_Flag = 11

! - remapage des descripteurs
    tconfig%iindice(005001) = tconfig%iindice(005002)
    tconfig%iindice(006001) = tconfig%iindice(006002)
    tconfig%iindice(007030) = tconfig%iindice(007001)
    tconfig%iindice(012101) = tconfig%iindice(012001)
    tconfig%iindice(012103) = tconfig%iindice(012003)
    tconfig%iindice(031002) = tconfig%iindice(031001)

  CALL RadiosondageTac(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('TempsTac',1,zhook_handle)

END SUBROUTINE TempsTac

!**************************************************************************************************
! Subroutine/Function | PilotTac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 10/01/2017
!--------------------------------------------------------------------------------------------------
! Description : Pilot TAC (301001)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE PilotTac(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('PilotTac',0,zhook_handle)

  IdRadiosonde       = 15
  TypeMessage        = 6
  SousTypeMessage    = (/32,33,132/)
  Vertical_Unit_Flag = 12

! - remapage des descripteurs
    tconfig%iindice(031002) = tconfig%iindice(031001)
    tconfig%iindice(007030) = tconfig%iindice(007001)

  CALL RadiosondageTac(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('PilotTac',1,zhook_handle)

END SUBROUTINE PilotTac

!**************************************************************************************************
! Subroutine/Function | RadiosondageTac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 10/11/2017
!--------------------------------------------------------------------------------------------------
! Description : temptac, temptacs, pilottac data Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE RadiosondageTac(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(3), INTENT(IN)     :: SousTypeMessage
  INTEGER(KIND=jpim),INTENT(IN)                    :: IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i,iretalloc,i1,i2,iz
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate, iflag_omm, iflag_odb, NbValidLevel,FcqInfo
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: Pos_null
  REAL(KIND=jprd)                                  :: zhook_handle,zz1,zz2,zdeltaz,ZLimit
  REAL(KIND=jprd), DIMENSION(103)                  :: zatmstd
  CHARACTER(LEN=20)                                :: s_nom_brut
  INTEGER(KIND=jpim)                               :: force_profil
  INTEGER(KIND=jpim), DIMENSION(:),ALLOCATABLE     :: ielimine,ilayer
  INTEGER(KIND=jpim), DIMENSION(12), PARAMETER     :: NivStdMod = (/95000,90000,80000,75000,65000,60000,55000,45000,35000,&
                                                      & 27500,22500,17500/)
  TYPE(TempOmm) :: Message

  IF (lhook) CALL Dr_Hook('RADIOSONDAGETAC',0,zhook_handle)

  zatmstd(1:103)=(/                            0._JPRD,   40._JPRD,   80._JPRD,  120._JPRD,  160._JPRD, &
       &             200._JPRD,  243._JPRD,  287._JPRD,  333._JPRD,  384._JPRD,  440._JPRD,  500._JPRD, &
       &             566._JPRD,  637._JPRD,  714._JPRD,  798._JPRD,  888._JPRD,  986._JPRD, 1092._JPRD, &
       &            1206._JPRD, 1328._JPRD, 1459._JPRD, 1600._JPRD, 1750._JPRD, 1910._JPRD, 2080._JPRD, &
       &            2261._JPRD, 2452._JPRD, 2653._JPRD, 2865._JPRD, 3087._JPRD, 3319._JPRD, 3561._JPRD, &
       &            3811._JPRD, 4079._JPRD, 4335._JPRD, 4607._JPRD, 4885._JPRD, 5168._JPRD, 5455._JPRD, &
       &            5745._JPRD, 6038._JPRD, 6331._JPRD, 6624._JPRD, 6915._JPRD, 7205._JPRD, 7494._JPRD, &
       &            7783._JPRD, 8072._JPRD, 8361._JPRD, 8650._JPRD, 8941._JPRD, 9232._JPRD, 9524._JPRD, &
       &            9817._JPRD,10110._JPRD,10403._JPRD,10696._JPRD,10987._JPRD,11278._JPRD,11569._JPRD, &
       &           11861._JPRD,12157._JPRD,12455._JPRD,12675._JPRD,13062._JPRD,13371._JPRD,13684._JPRD, &
       &           14000._JPRD,14319._JPRD,14640._JPRD,14962._JPRD,15289._JPRD,15633._JPRD,16001._JPRD, &
       &           16403._JPRD,16846._JPRD,17337._JPRD,17881._JPRD,18484._JPRD,19147._JPRD,19876._JPRD, &
       &           20671._JPRD,21535._JPRD,22476._JPRD,23514._JPRD,24666._JPRD,25945._JPRD,27362._JPRD, &
       &           28926._JPRD,30642._JPRD,32511._JPRD,34538._JPRD,36719._JPRD,39048._JPRD,41518._JPRD, &
       &           44118._JPRD,46836._JPRD,49658._JPRD,52561._JPRD,55511._JPRD,58495._JPRD,65005._JPRD /)

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- recuperation du nombre de niveaux
    IF (values(j*kel+tconfig%iindice(031002)) /= rabsi .AND. values(j*kel+tconfig%iindice(031002)) > 0._jprd) THEN
      Message%Head%NbLevels = NINT(values(j*kel+tconfig%iindice(031002)))
      ALLOCATE(Message%Bodies(Message%Head%NbLevels),STAT=iretalloc)
      IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot allocate Message%Bodies(:)")

! --- recuperation et controle de la date uniquement si = rabsi
      t_date(:) = 0._jprd
      inddate = tconfig%iindice(004001)
      t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
      IF (ANY(t_date(1:6) == rabsi)) THEN
        iterr(3) = iterr(3) + 1
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
      Message%Head%Date  = t_date(1)*10000+t_date(2)*100+t_date(3)
      Message%Head%Heure = t_date(4)*10000+t_date(5)*100+t_date(6)

! --- controle lat/lon
      Message%Head%latitude  = values(j*kel+tconfig%iindice(005001))
      Message%Head%longitude = values(j*kel+tconfig%iindice(006001))
      IF (ABS(Message%Head%latitude) > 90. .OR. ABS(Message%Head%longitude) > 180.) THEN
        iterr(5) = iterr(5) + 1
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recupration du type de radiosonde
    Message%Head%radiosonde = IdRadiosonde
!    Message%Head%radiosonde = 255
    IF (values(j*kel+tconfig%iindice(002011)) /= rabsi) THEN
      Message%Head%radiosonde = NINT(values(j*kel+tconfig%iindice(002011)))
    ENDIF

! --- recuperation de l'amendement
    Message%Head%ammendement = ksec1(4)

! --- recuperation du type de message
    Message%Head%TypeMessage = TypeMessage

! --- recuperation du sous type de message (pour BUFR v.3 - ECMWF)
    SELECT CASE (Ksec1(7))
    CASE (1,4,91,101,109,112)
      Message%Head%STypeMessage = SousTypeMessage(1)
    CASE (2,5,92,102,111,113)
      Message%Head%STypeMessage = SousTypeMessage(2)
    CASE (3,6)
      Message%Head%STypeMessage = SousTypeMessage(3)
    CASE (7)
      Message%Head%STypeMessage = SousTypeMessage(1)
    CASE DEFAULT
      Message%Head%STypeMessage = SousTypeMessage(1)
      print *, "*** WARNING :sous-type incorrect ksec1(7)= ",ksec1(7), &
             & " Identifiant : ", NINT(values(j*kel+tconfig%iindice(001001)))*1000 &
             &                  + NINT(values(j*kel+tconfig%iindice(001002)))
      print *, "*** force au sous-type :",SousTypeMessage(1)
    END SELECT

! --- informations necessaires pour fcqodb.F90
    FcqInfo = Message%Head%TypeMessage * 100000 + &
            & Message%Head%STypeMessage * 100 + &
            & Vertical_Unit_Flag
    SELECT CASE (FcqInfo)                        ! on ne doit pas rencontrer d'autres cas
    CASE (503511,503611,503711,510911,511111)
      Message%Head%FcqInfo = 52
      ZLimit = 10000._jprd
    CASE (513511)
      Message%Head%FcqInfo = 53
      ZLimit = 10000._jprd
    CASE (603211,603311,613211,611211,611311)
      Message%Head%FcqInfo = 50
      ZLimit = 10000._jprd
    CASE (603212,603312,613212,611212,611312)
      Message%Head%FcqInfo = 51
      ZLimit = -16179.7_jprd
    END SELECT

! --- recuperation WMO number ou de l'identifiant
    Message%Head%identifiant = ""
    IF (Message%Head%STypeMessage == 135) THEN
      s_nom_brut = ADJUSTL(CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000))
      Pos_null = INDEX(s_nom_brut,ACHAR(0))
      IF (Pos_null > 1) THEN
        Message%Head%identifiant(1:Pos_null-1) = s_nom_brut(1:Pos_null-1)
      ELSE IF (Pos_null == 0) THEN
        Message%Head%identifiant(1:MIN(LEN_TRIM(s_nom_brut),8)) = s_nom_brut(1:MIN(LEN_TRIM(s_nom_brut),8))
      ENDIF
    ELSE
      IF (Message%Head%STypeMessage /= SousTypeMessage(1) .AND. (values(j*kel+tconfig%iindice(001001)) == rabsi .OR. &
        & values(j*kel+tconfig%iindice(001002)) == rabsi)) THEN
        s_nom_brut = ADJUSTL(CVALS(NINT(values(j*kel+tconfig%iindice(001011)))/1000))
        Pos_null = INDEX(s_nom_brut,ACHAR(0))
        IF (Pos_null > 1) THEN
          Message%Head%identifiant(1:Pos_null-1) = s_nom_brut(1:Pos_null-1)
        ELSE IF (Pos_null == 0) THEN
          Message%Head%identifiant(1:MIN(LEN_TRIM(s_nom_brut),8)) = s_nom_brut(1:MIN(LEN_TRIM(s_nom_brut),8))
        ENDIF
      ELSE
        IF (values(j*kel+tconfig%iindice(001001)) == rabsi .OR. values(j*kel+tconfig%iindice(001002)) == rabsi) THEN
          DEALLOCATE(Message%Bodies,STAT=iretalloc)
          IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
          CYCLE
        ELSE  
          WRITE(Message%Head%identifiant,'(3x,i5.5)')  NINT(values(j*kel+tconfig%iindice(001001)))*1000 &
                                                 & + NINT(values(j*kel+tconfig%iindice(001002)))
        ENDIF
      ENDIF
    ENDIF

! --- recuperation et controle de la temperature de la mer
    Message%Head%Tmer = rabso
    IF (tconfig%iindice(022043) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(022043)) /= rabsi) THEN
        Message%Head%Tmer = values(j*kel+tconfig%iindice(022043))
      ENDIF
    ENDIF

! --- recuperation et controle de l'altitude
    Message%Head%altitude = rabso
    IF (values(j*kel+tconfig%iindice(007030)) /= rabsi) THEN
      Message%Head%altitude = values(j*kel+tconfig%iindice(007030))
    ENDIF

    Message%bodies(:)%T2m       = rabso
    Message%bodies(:)%Td        = rabso
    Message%bodies(:)%NivPress  = rabso
    Message%bodies(:)%Geopo     = rabso
    Message%bodies(:)%DeltaLat  = 0.
    Message%bodies(:)%DeltaLon  = 0.
    Message%bodies(:)%DeltaTime = 0.
    Message%bodies(:)%dd        = rabso
    Message%bodies(:)%ff        = rabso
    Message%bodies(:)%Flag      = rabso

    force_profil = 0  ! on force de faire un profil au depart
    NbValidLevel = Message%Head%NbLevels
    DO i = 0, Message%Head%NbLevels - 1
      SELECT CASE (Vertical_Unit_Flag)
      CASE (11)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007004)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007004)) > 0._jprd) THEN
          Message%bodies(i+1)%NivPress = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(007004))
          iflag_odb = 0
          IF (ANY(NINT(Message%bodies(i+1)%NivPress) .EQ. NivStdMod(:))) iflag_odb = IBSET(iflag_odb,8)
        ELSE
          NbValidLevel = NbValidLevel - 1
          CYCLE
        ENDIF
      CASE(12)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010003)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010003)) > 0._jprd) THEN
          Message%bodies(i+1)%NivPress = -(values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010003)))
          iflag_odb = 0
        ELSE
          NbValidLevel = NbValidLevel - 1
          CYCLE
        ENDIF
      END SELECT

      SELECT CASE (Ksec1(7))
      CASE (91,92,101,102)
! Vertical sounding significance (ECMWF OLD BUFR)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008001)) /= rabsi) THEN
          iflag_omm = NINT(values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008001)))
          IF (iflag_omm /= 127) THEN
!          iflag_odb = 0
            IF (IBITS(iflag_omm,6,1) == 1) iflag_odb = IBSET(iflag_odb,9) !surface
            IF (IBITS(iflag_omm,5,1) == 1) iflag_odb = IBSET(iflag_odb,8) !standard level
            IF (IBITS(iflag_omm,4,1) == 1) iflag_odb = IBSET(iflag_odb,7) !tropopause
            IF (IBITS(iflag_omm,3,1) == 1) iflag_odb = IBSET(iflag_odb,6) !max wind level
            IF (IBITS(iflag_omm,2,1) == 1) iflag_odb = IBSET(iflag_odb,5) !significant tempe level
            IF (IBITS(iflag_omm,1,1) == 1) iflag_odb = IBSET(iflag_odb,4) !significant wind level
            iflag_odb = IBSET(iflag_odb,Vertical_Unit_Flag)                !  vertical coordinate in Pa or m.
            IF (IBITS(iflag_odb,8,1) == 1 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,14) ! Part C
            ENDIF
            IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part D
              iflag_odb = IBSET(iflag_odb,14) ! Part D
            ENDIF
             IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress >= ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part B
            ENDIF
            IF (Vertical_Unit_Flag == 12) Message%bodies(i+1)%NivPress = ABS(Message%bodies(i+1)%NivPress)
            Message%Bodies(i+1)%Flag = iflag_odb
          ENDIF
        ENDIF
      CASE DEFAULT
! Extended vertical sounding significance
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008042)) /= rabsi) THEN
          iflag_omm = NINT(values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(008042)))
          IF (iflag_omm /= 262143) THEN
!            iflag_odb = 0
            IF (IBITS(iflag_omm,17,1) == 1) iflag_odb = IBSET(iflag_odb,9) !surface
            IF (IBITS(iflag_omm,16,1) == 1) iflag_odb = IBSET(iflag_odb,8) !standard level
            IF (IBITS(iflag_omm,15,1) == 1) iflag_odb = IBSET(iflag_odb,7) !tropopause
            IF (IBITS(iflag_omm,14,1) == 1) iflag_odb = IBSET(iflag_odb,6) !max wind level
            IF (IBITS(iflag_omm,13,1) == 1) iflag_odb = IBSET(iflag_odb,5) !significant tempe level
            IF (IBITS(iflag_omm,11,1) == 1) iflag_odb = IBSET(iflag_odb,4) !significant wind level
            iflag_odb = IBSET(iflag_odb,Vertical_Unit_Flag)                ! vertical coordinate in Pa or m.
            IF (IBITS(iflag_odb,8,1) == 1 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,14) ! Part C
            ENDIF
            IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress < ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part D
              iflag_odb = IBSET(iflag_odb,14) ! Part D
            ENDIF
            IF (IBITS(iflag_odb,8,1) == 0 .AND. Message%bodies(i+1)%NivPress >= ZLimit) THEN
              iflag_odb = IBSET(iflag_odb,13) ! Part B
            ENDIF
            IF (Vertical_Unit_Flag == 12) Message%bodies(i+1)%NivPress = ABS(Message%bodies(i+1)%NivPress)
            Message%Bodies(i+1)%Flag = iflag_odb
          ENDIF
        ENDIF
      END SELECT

      SELECT CASE (Message%Head%TypeMessage)
      CASE (5)
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012101)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012101)) > 0._jprd) THEN
          Message%bodies(i+1)%T2m = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012101))
        ENDIF
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012103)) /= rabsi .AND. &
          & values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012103)) > 0._jprd) THEN
          Message%bodies(i+1)%Td = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(012103))
        ENDIF
        IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010009)) /= rabsi) THEN
          Message%bodies(i+1)%Geopo = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(010009)) * RG
        ENDIF
      END SELECT
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(005015)) /= rabsi) THEN
        Message%bodies(i+1)%DeltaLat = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(005015))
        force_profil = 1 ! on autorise un traitement type 'avion'
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(006015)) /= rabsi) THEN
        Message%bodies(i+1)%DeltaLon = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(006015))
        force_profil = 1 ! on autorise un traitement type 'avion'
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(004086)) /= rabsi) THEN
        Message%bodies(i+1)%DeltaTime = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(004086))
        force_profil = 1 ! on autorise un traitement type 'avion'
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011001)) /= rabsi) THEN
        Message%bodies(i+1)%dd = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011001))
      ENDIF
      IF (values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011002)) /= rabsi) THEN
        Message%bodies(i+1)%ff = values(j*kel+tconfig%ioffset(1)*i+tconfig%iindice(011002))
      ENDIF
    ENDDO
    Message%Head%NbLevels = NbValidLevel

!FGFG type de temp 0=TAC, 1=std, 2=HR
    IF (Message%Head%ammendement < 50 .AND. Message%Head%NbLevels > NbMinLevelHr) Message%Head%FcqInfo  = Message%Head%FcqInfo+200
    IF (Message%Head%ammendement < 50 .AND. Message%Head%NbLevels <= NbMinLevelHr) Message%Head%FcqInfo = Message%Head%FcqInfo+100

!FGFG on supprime tout ce qui n'est pas avec delta lat/lon/time pour les temp
    SELECT CASE (Message%Head%TypeMessage*10+force_profil)
    CASE (50)
      IF (ElimTemp0) THEN
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
    CASE (60)
      IF (ElimPilot0) THEN
        DEALLOCATE(Message%Bodies,STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")
        CYCLE
      ENDIF
    END SELECT

    select case (Message%Head%TypeMessage)
    case (5)
    if (Message%Head%NbLevels > NbMinLevelHr) then
      allocate(ielimine(Message%Head%NbLevels),stat=iretalloc)
      allocate(ilayer(Message%Head%NbLevels),stat=iretalloc)
      ielimine(:)=0
      do i1 = 1, Message%Head%NbLevels
        ilayer(i1)=103
        do iz=2,103
          if(Message%bodies(i1)%Geopo < (zatmstd(iz)*9.81_JPRD) ) then
            ilayer(i1)=iz-1
            exit
          endif
        enddo
      enddo
      do i1 = 2, Message%Head%NbLevels
        if (IBITS(NINT(Message%Bodies(i1)%Flag),8,1) == 1) cycle
        zz1=Message%bodies(i1)%Geopo
        zdeltaz=(zatmstd(ilayer(i1)+1)-zatmstd(ilayer(i1)))*9.81_JPRD/(real(NFREQVERT_TPHR)/51._JPRD)
        do i2 = 1,i1-1
          if ( ielimine(i2) == 0 ) then
            zz2=Message%bodies(i2)%Geopo
            if ( abs(zz2-zz1) < zdeltaz ) then
              ielimine(i1)=1
              Message%bodies(i1)%T2m       = rabso
              Message%bodies(i1)%Td        = rabso
              Message%bodies(i1)%NivPress  = rabso
              Message%bodies(i1)%Geopo     = rabso
              Message%bodies(i1)%dd        = rabso
              Message%bodies(i1)%ff        = rabso
              Message%bodies(i1)%Flag      = rabso
              exit
            endif
          endif
        enddo
      enddo
      do i1 = 2, Message%Head%NbLevels
        if (IBITS(NINT(Message%Bodies(i1)%Flag),8,1) == 1) cycle
        if ( ielimine(i1) == 0 ) then
          zz1=Message%bodies(i1)%Geopo
          zdeltaz=(zatmstd(ilayer(i1)+1)-zatmstd(ilayer(i1)))*9.81_JPRD/(real(NFREQVERT_TPHR)/102._JPRD)
          do i2 = 1,i1-1
            if ( (ielimine(i2) == 0) .AND. (ilayer(i2) == ilayer(i1)) ) then
              zz2=Message%bodies(i2)%Geopo
              if ( abs(zz2-zz1) < zdeltaz ) then
                ielimine(i1)=1
                Message%bodies(i1)%T2m       = rabso
                Message%bodies(i1)%Td        = rabso
                Message%bodies(i1)%NivPress  = rabso
                Message%bodies(i1)%Geopo     = rabso
                Message%bodies(i1)%dd        = rabso
                Message%bodies(i1)%ff        = rabso
                Message%bodies(i1)%Flag      = rabso
                exit
              endif
            endif
          enddo
        endif
      enddo

      write(batout,'("  - ON CONSERVE ",I4," NIVEAUX SUR ",I4)') Message%Head%NbLevels-sum(ielimine),Message%Head%NbLevels
      deallocate(ielimine,stat=iretalloc)
      deallocate(ilayer,stat=iretalloc)
      IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate ielimine(:)")
    endif
    end select

    IF (TempSondOrTraj) THEN
      IF (force_profil == 1 .and. TempSondSplit) THEN
        WRITE(batout,'("  - on demande un profil avec decoupage")')
        CALL Post_Radiosondage2(kobs,kw,Message,t_date,TabSlots,iterr)
      ELSE
!        WRITE(batout,*) "  - on demande un profil simple"
        CALL Post_Radiosondage1(kobs,kw,Message,t_date,TabSlots,iterr)
      ENDIF
    ELSE
      IF (force_profil == 0) THEN
!        WRITE(batout,*) "  - on force un profil simple"
        CALL Post_Radiosondage1(kobs,kw,Message,t_date,TabSlots,iterr)
      ELSE
        WRITE(batout,'("  - on demande une trajectoire")')
        CALL Post_Radiosondage3(kobs,kw,Message,t_date,TabSlots,iterr)
      ENDIF
    ENDIF

    DEALLOCATE(Message%Bodies,STAT=iretalloc)
    IF (iretalloc /=0) CALL Abor1("** ERROR : Temp() cannot deallocate Message%Bodies(:)")

  ENDDO

  IF (lhook) CALL Dr_Hook('RADIOSONDAGETAC',1,zhook_handle)

END SUBROUTINE RadiosondageTac

!**************************************************************************************************
! Subroutine/Function | buoytac
>>>>>>> mf-CY46T1_bf.02
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 11/05/2015
!--------------------------------------------------------------------------------------------------
! Description : TAC Buoy data (308003) Bufr to bator converter
!--------------------------------------------------------------------------------------------------
! History : 
!**************************************************************************************************
<<<<<<< HEAD
SUBROUTINE Buoy_old(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
=======
SUBROUTINE Buoytac(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
>>>>>>> mf-CY46T1_bf.02
  TYPE(TDate),DIMENSION(:),INTENT(IN)              :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
<<<<<<< HEAD
  INTEGER(KIND=jpim),DIMENSION(6)                  :: t_date
  INTEGER(KIND=jpim)                               :: statid, i_TypeSta
  INTEGER(KIND=jpim)                               :: i_ammend, Hu
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Tmer, Pres, Pmer, dd, ff, Nebul
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('BUOY_OLD',0,zhook_handle)
=======
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  INTEGER(KIND=jpim)                               :: statid, i_TypeSta
  INTEGER(KIND=jpim)                               :: i_ammend, Hu
  REAL(KIND=jprb)                                  :: vlat, vlon, T2m, Td, Tmer, Pres, Pmer, dd, ff, Nebul
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('BUOYTAC',0,zhook_handle)
>>>>>>> mf-CY46T1_bf.02

  iobs0     = kobs

! - boucle sur les subsets
  DO j=0, ksup(6)-1

! --- recuperation identifiant
    IF (values(j*kel+tconfig%iindice(001005)) /= rabsi) THEN
      statid = NINT(values(j*kel+tconfig%iindice(001005)))
    ELSE
      iterr(1) = iterr(1) + 1
      CYCLE
    ENDIF

! --- recuperation du type de station
    i_TypeSta = 3

! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
<<<<<<< HEAD
    t_date(:) = 0
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (ANY(t_date(1:5) == rabsi) .OR. &
        & .NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
=======
    t_date(:) = 0._jprd
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
>>>>>>> mf-CY46T1_bf.02
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

!FGFG impression
!write(batout,'(A8,X,I2,X,F9.4,X,F9.4,X,I8,I6)') clsid(kobs),i_ammend,vlat,vlon,
!nint(zent(kobs,NCIDAT)),nint(zent(kobs,NCIETM))
!FGFG
    kobs = kobs + 1
    iw0  = kw

<<<<<<< HEAD
    zent(kobs,NCIOTP) = NDRIBU
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = NDRBCD
=======
    zent(kobs,NCIOTP) = 4
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = 165
>>>>>>> mf-CY46T1_bf.02
    WRITE(clsid(kobs),'(1x,i7.7)') statid ! identifiant bouee
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr

! --- recuperation et controle de la pression et de la pmer
    Pres = rabso
    Pmer = rabso
    IF (values(j*kel+tconfig%iindice(010004)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(010004))
      kw = kw + 1
      zwagon(kw,1) = 1
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ELSE IF (values(j*kel+tconfig%iindice(010051)) /= rabsi) THEN
      Pmer = values(j*kel+tconfig%iindice(010051))
      Pres = -Pmer
      kw = kw + 1
      zwagon(kw,1) = 1
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = 0.
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de Tmer
    Tmer = rabso
    IF (values(j*kel+tconfig%iindice(022042)) /= rabsi) THEN
      Tmer = values(j*kel+tconfig%iindice(022042))
      kw = kw + 1
      zwagon(kw,1) = 11
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Tmer
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
    IF (values(j*kel+tconfig%iindice(012004)) /= rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012004))
      kw = kw + 1
      zwagon(kw,1) = 39
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(012006)) /= rabsi) THEN
      Td = values(j*kel+tconfig%iindice(012006))
    ENDIF

!FGFG
!print *, "T : ",j*kel+tconfig%iindice(012001)," = ",T2m
!print *, "Td : ",j*kel+tconfig%iindice(012194)," = ",Td
!FGFG
! --- calcul de l'humidite a 2m
    Hu = nabso
<<<<<<< HEAD
    IF ( (T2m /= rabso .AND. T2m > 100._jprd ) .AND. & 
       & (Td  /= rabso .AND. Td  > 100._jprd ) .AND. Td <= T2m) THEN 
      Hu = NINT(100._jprd * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = Varno%rh2m
=======
    IF ( (T2m /= rabso .AND. T2m /= 0. ) .AND. (Td /= rabso .AND. Td /= 0. ) .AND. Td <= T2m) THEN
      Hu = NINT(100. * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = 40
>>>>>>> mf-CY46T1_bf.02
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = 2048
    ENDIF

! --- recuperation et controle de nebulosite totale
    IF (tconfig%iindice(020010) /= -1) THEN
      Nebul = nabso
      IF (values(j*kel+tconfig%iindice(020010)) /=rabsi) THEN
        Nebul = NINT(values(j*kel+tconfig%iindice(020010)))
        kw = kw + 1
        zwagon(kw,1) = 91
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Nebul
        zwagon(kw,5) = 2048
      ENDIF
    ENDIF

! --- recuperation et controle de DD et FF
    dd = rabso
    ff = rabso
<<<<<<< HEAD
    IF (values(j*kel+tconfig%iindice(011011)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011011))
      kw = kw + 1
      zwagon(kw,1) = 41
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = dd
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(011012)) /= rabsi) THEN
      ff = values(j*kel+tconfig%iindice(011012))
      zwagon(kw,3) = ff
=======
    IF (values(j*kel+tconfig%iindice(011011)) /= rabsi .and. values(j*kel+tconfig%iindice(011012)) /= rabsi) THEN
      dd = values(j*kel+tconfig%iindice(011011))
      ff = values(j*kel+tconfig%iindice(011012))
      kw = kw + 1
      zwagon(kw,1) = 41
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = 2048
      IF (dd == 0._jprd .AND. ff > 0._jprd) kw = kw - 1
>>>>>>> mf-CY46T1_bf.02
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

<<<<<<< HEAD
  IF (lhook) CALL Dr_Hook('BUOY_OLD',1,zhook_handle)

END SUBROUTINE BUOY_OLD

!**************************************************************************************************
! Subroutine/Function | amdar_old
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 09/05/2017
!--------------------------------------------------------------------------------------------------
! Description : AMDAR data BUFR to bator for template 301001 
!--------------------------------------------------------------------------------------------------
! History :
!           09/05/2017 E. Whelan copy original MF amdar subroutine
!**************************************************************************************************
SUBROUTINE amdar_old(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN)              :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0,j,i
  INTEGER(KIND=jpib)                               :: iw0
  INTEGER(KIND=jpim)                               :: inddate
  INTEGER(KIND=jpim),DIMENSION(6)                  :: t_date
  INTEGER(KIND=jpim)                               :: i_phase_vol, i_navi_system, iden_len, iflag
  INTEGER(KIND=jpim)                               :: i_ammend, Hu, ichar0
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, Pres, dd, ff
  REAL(KIND=jprb)                                  :: zhook_handle
  CHARACTER(LEN=8)                                 :: s_ident

  IF (lhook) CALL Dr_Hook('AMDAR_OLD',0,zhook_handle)

  iobs0 = kobs
  iw0   = kw
=======
  IF (lhook) CALL Dr_Hook('BUOYTAC',1,zhook_handle)

END SUBROUTINE BUOYTAC

!**************************************************************************************************
! Subroutine/Function | Synop_8
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 09/05/2016
!--------------------------------------------------------------------------------------------------
! Description : for synop template 307005
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Synop_8(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: iobs0, j, iw0
  INTEGER(KIND=jpim)                               :: iter_rr
  INTEGER(KIND=jpim),DIMENSION(1,2)                :: jump
  REAL(KIND=jprd)                                  :: zhook_handle
  LOGICAL                                          :: l_ship, l_radome

  IF (lhook) CALL Dr_Hook('SYNOP_8',0,zhook_handle)
>>>>>>> mf-CY46T1_bf.02

! - boucle sur les subsets
  DO j=0, ksup(6)-1

<<<<<<< HEAD
! --- controle lat/lon
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
    IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
      iterr(5) = iterr(5) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de la date
    t_date(:) = 0
    inddate = tconfig%iindice(004001)
    t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
    IF (ANY(t_date(1:5) == rabsi) .OR. &
        & .NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
      iterr(3) = iterr(3) + 1
      CYCLE
    ENDIF

! --- recuperation et controle de l'altitude
    Pres = rabso
    IF (values(j*kel+tconfig%iindice(007002)) /= rabsi) THEN
      Pres = values(j*kel+tconfig%iindice(007002))
      iflag = 4096
    ELSE
      iterr(10) = iterr(10) + 1
      CYCLE
    ENDIF

! --- recuperation phase de vol
    i_phase_vol = 7
    IF (values(j*kel+tconfig%iindice(008004)) /= rabsi) THEN
      SELECT CASE (NINT(values(j*kel+tconfig%iindice(008004))))
      CASE (2:6)
        i_phase_vol = NINT(values(j*kel+tconfig%iindice(008004)))
      END SELECT
    ENDIF

! --- recuperation systeme de navigation
    i_navi_system = 7
    IF (values(j*kel+tconfig%iindice(002061)) /= rabsi) THEN
      i_navi_system = NINT(values(j*kel+tconfig%iindice(002061)))
    ENDIF

! --- recuperation identifiant
    s_ident = ""
    IF (tconfig%iindice(001006) /= rabsi) THEN
      iden_len = MOD(NINT(values(j*kel+tconfig%iindice(001006))),1000)
      s_ident(1:MIN(iden_len,8)) = CVALS(NINT(values(j*kel+tconfig%iindice(001006)))/1000)(1:MIN(iden_len,8))
    ENDIF
    ichar0 = index(s_ident,ACHAR(0))
    IF (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
=======
    iobs0  = kobs
    iw0    = kw
    l_ship = .FALSE.
    l_radome  = .FALSE.
    jump(:,:) = 0

! - calcul des sauts
    iter_rr   = tconfig%icheck(1)

! - remapage des descripteurs
    tconfig%iindice(007030) = tconfig%iindice(007001)
    tconfig%iindice(012101) = tconfig%iindice(012004)
    tconfig%iindice(012103) = tconfig%iindice(012006)
    tconfig%iindice(022043) = tconfig%iindice(022042)
    tconfig%iindice(011001) = tconfig%iindice(011011)
    tconfig%iindice(011002) = tconfig%iindice(011012)

! - appel de la subroutine de decodage principal
    CALL SynopTac(kobs,kw,kel,tconfig,iterr,j,0,0,0,0,0,iter_rr,l_ship,l_radome,TabSlots)

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL DR_HOOK('SYNOP_8',1,zhook_handle)

END SUBROUTINE Synop_8

!**************************************************************************************************
! Subroutine/Function | SynopTac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 05/07/2010
!--------------------------------------------------------------------------------------------------
! Description : common decoding process for synop TAC data (DRAFT)
!--------------------------------------------------------------------------------------------------
! History :
!           29/01/2014 suppression du code pays dans le statid (stocke dans i_pays_orig)
!           30/01/2014 cas des plateformes sur liste (heritage oulan) + codetype radome
!           08/04/2015 traitement particulier des radomes francais
!           18/02/2016 traitement des \0 eventuels dans les statid
!           08/07/2016 changement dans l'ordre des RR + supression du seuil 500m pour Pmer
!**************************************************************************************************
SUBROUTINE SynopTac(kobs,kw,kel,tconfig,iterr,j,jump1,jump2,jump3,jump4,jump5,iter_rr,l_ship,l_radome,TabSlots)
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel,j,iter_rr
  INTEGER(kind=jpim), INTENT(IN)                   :: jump1,jump2,jump3,jump4,jump5
  LOGICAL, INTENT(INOUT)                           :: l_ship, l_radome
  TYPE(bufrfileconfig), INTENT(IN)                 :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim)                               :: i_Prescd, i_valid, Nebul, dd, i, ichar0
  INTEGER(KIND=jpim)                               :: i_indic_omm, i_pays_orig, inddate, i_TypeSta, i_ammend, i_cod
  REAL(KIND=jprd),DIMENSION(6)                     :: t_date
  REAL(KIND=jprd),DIMENSION(5,2)                   :: t_rr
  REAL(KIND=jprd)                                  :: vlat, vlon, T2m, Td, valt, pmer, pres, Hu, ff, snow
  REAL(KIND=jprd)                                  :: zdelta, zes, zesop, zqs, zq, zqeefh,tmer
  REAL(KIND=jprd)                                  :: zhook_handle
  CHARACTER(LEN=8)                                 :: s_ident
  CHARACTER(len=80)                                :: chaine
  LOGICAL                                          :: l_synor
  INTEGER(kind=jpim), DIMENSION(20)                :: PlatformList    ! a deplacer en variable 'module'
  INTEGER(kind=jpim), DIMENSION(5)                 :: FrenchStates

  IF (lhook) CALL Dr_Hook('SYNOPTAC',0,zhook_handle)

  i_valid            = 0
  PlatformList(:)    = -1
!  Origine(:) = -1
  PlatformList(1:12) = (/1300,1400,1401,2517,6252,6254,6320,6321,10004,10007,10015,10124/)
  FrenchStates(1:5)  = (/118,306,412,504,614/)
!  Origine(1:8) = (/80,81,89,180,181,202,212,242/)
  l_synor            = .FALSE.
  kobs               = kobs + 1

! --- recuperation identifiant
  i_indic_omm = 0
  i_pays_orig = 0
  s_ident = ""
  IF (tconfig%iindice(001001) /= -1) THEN
    IF (values(j*kel+tconfig%iindice(001001))/=rabsi .AND. values(j*kel+tconfig%iindice(001002))/=rabsi &
       & .AND. values(j*kel+tconfig%iindice(001001))/= 0._jprd) THEN
      i_indic_omm = NINT(values(j*kel+tconfig%iindice(001001)))*1000+NINT(values(j*kel+tconfig%iindice(001002)))
      IF (tconfig%iindice(001101) /= -1) i_pays_orig  = NINT(values(j*kel+tconfig%iindice(001101)))
      WRITE(clsid(kobs),'(3x,i5.5)') i_Indic_Omm
    ELSEIF (values(j*kel+tconfig%iindice(001101))/=rabsi .AND. values(j*kel+tconfig%iindice(001102))/=rabsi) THEN
      i_pays_orig  = NINT(values(j*kel+tconfig%iindice(001101)))
      i_indic_omm = NINT(values(j*kel+tconfig%iindice(001102)))
      WRITE(clsid(kobs),'(i8.8)') i_Indic_Omm
    ELSE
      iterr(12) = iterr(12) + 1
      i_valid = 1
    ENDIF
  ELSEIF (tconfig%iindice(001011) /= -1) THEN
    IF (values(j*kel+tconfig%iindice(001011)) /= rabsi) THEN
      s_ident = cvals(NINT(values(j*kel+tconfig%iindice(001011)))/1000)(1:8)
      ichar0  = index(s_ident,ACHAR(0))
      if (ichar0 > 0) s_ident(ichar0:8) = REPEAT(" ",(8 - ichar0 + 1))
      clsid(kobs)(1:8)  = ADJUSTL(s_ident)
    ELSE
      iterr(12) = iterr(12) + 1
      i_valid = 1
    ENDIF
  ENDIF

!FGFG probleme des radome et synor
  IF (l_radome) THEN
    IF (ksec1(7) == 50) THEN
      l_synor = .TRUE.
      l_radome = .FALSE.
    ELSE
      SELECT CASE (LPacome)
      CASE (.TRUE.)
        IF (ANY(FrenchStates(:) .EQ. i_pays_orig) .AND. .NOT.ANY(Origine(:) .EQ. ksec1(7))) THEN
          i_valid   = 1
          iterr(15) = iterr(15) + 1
        ENDIF
      CASE (.FALSE.)
        IF (ANY(FrenchStates(:) .EQ. i_pays_orig)) THEN
          i_valid   = 1
          iterr(14) = iterr(14) + 1
        ENDIF
      END SELECT
    ENDIF
  ENDIF

!FGFG probleme des plateformes
  if (tconfig%iindice(001015) /= -1) then
    chaine = cvals(nint(values(j*kel+tconfig%iindice(001015)))/1000)(1:80)
    if (index(chaine,'Platform') > 0 .OR. index(chaine,'platform') > 0 .OR. index(chaine,'PLATFORM') > 0) then
      l_ship = .TRUE.
    endif
  endif
  if (ANY(PlatformList(:) .EQ. i_indic_omm)) THEN
    l_ship = .TRUE.
  endif
!FGFG

! --- controle lat/lon
  IF (tconfig%iindice(005001) /= -1) THEN
    vlat = values(j*kel+tconfig%iindice(005001))
    vlon = values(j*kel+tconfig%iindice(006001))
  ELSE
    vlat = values(j*kel+tconfig%iindice(005002))
    vlon = values(j*kel+tconfig%iindice(006002))
  ENDIF
  IF (ABS(vlat) > 90. .OR. ABS(vlon) > 180.) THEN
    iterr(5) = iterr(5) + 1
    i_valid = 1
  ENDIF

! --- recuperation et controle de la date
  t_date(:) = 0._jprd
  inddate = tconfig%iindice(004001)
  t_date(1:5) = values(j*kel+inddate:j*kel+inddate+4)
  IF (.NOT.(VerifDate(INT(t_date(1:6)),TabSlots))) THEN
    iterr(3) = iterr(3) + 1
    i_valid = 1
  ENDIF

  IF (i_valid == 0) THEN

! --- recuperation du type de station
    i_TypeSta = 3
    i_cod = 11
    IF (values(j*kel+tconfig%iindice(002001)) /= rabsi) THEN
      i_TypeSta = NINT(values(j*kel+tconfig%iindice(002001)))
      IF (i_TypeSta == 0) i_cod = 14
    ENDIF
    IF (l_synor) i_cod  = 15
    IF (l_radome) i_cod = 16
    IF (l_ship) i_cod   = i_cod + 10
! --- type de station a la BUFR ECMWF
    IF (Ksec1(7) == 170) i_cod = 170
    IF (Ksec1(7) == 172) i_cod = 170
    IF (Ksec1(7) == 176) i_cod = 170
    IF (Ksec1(7) == 178) i_cod = 170
    IF (Ksec1(7) == 180) i_cod = 182

! --- recuperation de l'altitude (baro en priorite)
    valt = rabso
    IF (tconfig%iindice(007030) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(007030)) /= rabsi) THEN
        valt = values(j*kel+tconfig%iindice(007030))
      ENDIF
    ENDIF
    IF (tconfig%iindice(007031) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(007031)) /= rabsi) THEN
        valt = values(j*kel+tconfig%iindice(007031))
      ENDIF
    ENDIF
>>>>>>> mf-CY46T1_bf.02

! --- recuperation de l'ammendement
    i_ammend = ksec1(4)

<<<<<<< HEAD
    kobs = kobs + 1
    iw0   = kw

    zent(kobs,NCIOTP) = 2
    IF (ksec1(7) == 142) THEN
      zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + 141
    ELSE
      zent(kobs,NCIOCH) = 10000 * i_phase_vol + 1000 * i_navi_system + ksec1(7)
    ENDIF
    zent(kobs,NCIRFL) = 11111
    clsid(kobs)(1:8) = ADJUSTL(s_ident)
=======
    zent(kobs,NCIOTP) = 1
    zent(kobs,NCIRFL) = 11111
    zent(kobs,NCIOCH) = 1000 * i_TypeSta + i_cod
>>>>>>> mf-CY46T1_bf.02
    zent(kobs,NCIDAT) = t_date(1)*10000+t_date(2)*100+t_date(3)
    zent(kobs,NCIETM) = t_date(4)*10000+t_date(5)*100+t_date(6)
    zent(kobs,NCILAT) = vlat
    zent(kobs,NCILON) = vlon
<<<<<<< HEAD
    zent(kobs,NCIALT) = Pres
    zent(kobs,NCISTD) = i_ammend               ! numero d'amendement
    zent(kobs,NCIRLN) = ktdlst(1)              ! type de codage bufr
=======
    zent(kobs,NCIALT) = valt
    zent(kobs,NCIRLN) = 1              ! bufrtype de type solomm
    zentsup(kobs,1)   = i_pays_orig

!FGFG impression
!write(batout,'(A8,X,I2,X,I2,X,F9.4,X,F9.4,X,F7.1,X,I8,I6)') clsid(kobs),i_cod,i_ammend,vlat,vlon,valt, &
!                                                          & nint(zent(kobs,NCIDAT)),nint(zent(kobs,NCIETM))
!FGFG

! --- recuperation et controle de la pression et de la pmer
    Pres = rabso
    Pmer = rabso
    i_Prescd = 5
    IF (values(j*kel+tconfig%iindice(010051)) /= rabsi .AND. NINT(values(j*kel+tconfig%iindice(010051))) /= 0) THEN
      Pmer = values(j*kel+tconfig%iindice(010051))
      i_Prescd = 0
    ELSE
      iterr(10) = iterr(10) + 1
    ENDIF
    IF (values(j*kel+tconfig%iindice(010004)) /= rabsi .AND. NINT(values(j*kel+tconfig%iindice(010004))) /= 0) THEN
      Pres = values(j*kel+tconfig%iindice(010004))
      i_Prescd = 1
    ELSE
      iterr(13) = iterr(13) + 1
    ENDIF
!FGFG
!print *, "pres : ",j*kel+tconfig%iindice(010004)," = ",Pres
!print *, "pmer : ",j*kel+tconfig%iindice(010051)," = ",Pmer
!FGFG
    IF (tconfig%iindice(007004) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(007004)) /= rabsi .AND. i_Prescd == 5) THEN
        SELECT CASE (NINT(values(j*kel+tconfig%iindice(007004))))
        CASE (85000)
          i_Prescd = 2
        CASE (70000)
          i_Prescd = 3
        CASE (90000)
          i_Prescd = 9
        CASE (100000)
          i_Prescd = 10
        CASE (50000)
          i_Prescd = 11
        CASE (92500)
          i_Prescd = 12
        END SELECT
      ENDIF
!FGFG
!print *, "nive : ",j*kel+tconfig%iindice(007004)," = ",i_prescd
!FGFG
    ENDIF

    zent(kobs,NCISTD) = i_ammend + i_Prescd*100000       ! numero d'amendement

    SELECT CASE (l_ship)
    CASE (.TRUE.)
      IF (Pmer /= rabso) THEN
        kw = kw + 1
        zwagon(kw,1) = 1
        zwagon(kw,2) = -Pmer
        zwagon(kw,3) = rabso
        zwagon(kw,4) = 0
        zwagon(kw,5) = 2048
!      ELSE IF (valt /= rabso .AND. Pres /= rabso) THEN
!        kw = kw + 1
!        zwagon(kw,1) = 1
!        zwagon(kw,2) = Pres
!        zwagon(kw,3) = rabso
!        zwagon(kw,4) = valt * RG
!        zwagon(kw,5) = 2048
      ENDIF
    CASE (.FALSE.)
      IF (valt /= rabso .AND. Pres /= rabso) THEN
        kw = kw + 1
        zwagon(kw,1) = 1
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = valt * RG
        zwagon(kw,5) = 2048
      ELSE IF (Pmer /= rabso .AND. valt /= rabso .AND. valt <=500.) THEN
        kw = kw + 1
        zwagon(kw,1) = 1
        zwagon(kw,2) = -Pmer
        zwagon(kw,3) = rabso
        zwagon(kw,4) = 0
        zwagon(kw,5) = 2048
      ELSE IF (values(j*kel+tconfig%iindice(007004)) /=rabsi .AND. &
             & values(j*kel+tconfig%iindice(010009)) /=rabsi .AND. valt /= rabso) THEN
        kw = kw + 1
        zwagon(kw,1) = 1
        zwagon(kw,2) = values(j*kel+tconfig%iindice(007004))
        zwagon(kw,3) = rabso
        zwagon(kw,4) = values(j*kel+tconfig%iindice(010009)) * RG
        zwagon(kw,5) = 2048
      ENDIF
    END SELECT

! --- recuperation de la Pmer (-> fcqodb)
    IF (Pmer /= rabso .AND. valt /= rabso) THEN
      kw = kw + 1
      zwagon(kw,1) = 108
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Pmer
      zwagon(kw,5) = 2048
    ENDIF
>>>>>>> mf-CY46T1_bf.02

! --- recuperation et controle de T et TD
    T2m = rabso
    Td  = rabso
<<<<<<< HEAD
    IF (values(j*kel+tconfig%iindice(012001))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012001))
      kw = kw + 1
      zwagon(kw,1) = 2
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = iflag
    ENDIF

!FGFG
!print *, "T : ",j*kel+tconfig%iindice(012001)," = ",T2m
!FGFG
=======
    IF (values(j*kel+tconfig%iindice(012101))/=rabsi) THEN
      T2m = values(j*kel+tconfig%iindice(012101))
      kw = kw + 1
      zwagon(kw,1) = 39
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = T2m
      zwagon(kw,5) = 2048
    ENDIF
    IF (values(j*kel+tconfig%iindice(012103))/=rabsi) THEN
      Td  = values(j*kel+tconfig%iindice(012103))
    ENDIF
!FGFG
!print *, "T : ",j*kel+tconfig%iindice(012101)," = ",T2m
!print *, "Td : ",j*kel+tconfig%iindice(012103)," = ",Td
!FGFG

! --- calcul de l'humidite a 2m
    Hu = nabso
    IF ( T2m /= rabso .AND. Td /= rabso .AND. Td <= T2m) THEN
      Hu = NINT(100._jprd * (EW(Td) / EW(T2m)))
      kw = kw + 1
      zwagon(kw,1) = 58
      zwagon(kw,2) = Pres
      zwagon(kw,3) = rabso
      zwagon(kw,4) = Hu
      zwagon(kw,5) = 2048
! --- calcul de l'humidite specifique
      IF ( Pres /= rabso) THEN
        zdelta = MAX(0._jprd,SIGN(1._jprd,RTT - T2m)) ! O=eau  1= glace
        zes    = FOEW(T2m,zdelta)
        zesop  = zes / Pres
        zqs    = FOQS(zesop)
        zq     = FOQS(Hu/100._jprd*zesop)
        zqeefh = zqs * 0.10_jprd
        kw = kw + 1
        zwagon(kw,1) = 7
        zwagon(kw,2) = Pres
        zwagon(kw,3) = zqeefh
        zwagon(kw,4) = zq
        zwagon(kw,5) = 2048
      ENDIF
    ENDIF

! --- recuperation et controle de nebulosite totale
    IF (tconfig%iindice(020010) /= -1) THEN
      Nebul = nabso
      IF (values(j*kel+tconfig%iindice(020010)+jump4) /=rabsi) THEN
        Nebul = NINT(values(j*kel+tconfig%iindice(020010)+jump4))
        kw = kw + 1
        zwagon(kw,1) = 91
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = Nebul
        zwagon(kw,5) = 2048
      ENDIF
!FGFG
!print *, "Neb : ",j*kel+tconfig%iindice(020010)+jump4," = ",Nebul
!FGFG
    ENDIF
>>>>>>> mf-CY46T1_bf.02

! --- recuperation et controle de DD et FF
    dd = nabso
    ff = rabso
<<<<<<< HEAD
    IF(values(j*kel+tconfig%iindice(011001)) /= rabsi .AND. &
      & values(j*kel+tconfig%iindice(011002)) /= rabsi) THEN
      dd = NINT(values(j*kel+tconfig%iindice(011001)))
      ff = values(j*kel+tconfig%iindice(011002))
      kw = kw + 1
      zwagon(kw,1) = 3
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = iflag
    ENDIF

    ZENT(kobs,NCINLV) = kw - iw0
    IF (iw0 == kw) THEN
      iterr(7) = iterr(7) + 1
      kobs = kobs - 1
    ENDIF

  ENDDO

  IF (lhook) CALL Dr_Hook('AMDAR_OLD',1,zhook_handle)

END SUBROUTINE amdar_old

!**************************************************************************************************
! Subroutine/Function | temptac
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 05/05/2016
!--------------------------------------------------------------------------------------------------
! Description : temp (309007)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Temp_old(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN)              :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('TEMP_OLD',0,zhook_handle)

  IdRadiosonde       = 255
  TypeMessage        = NTEMP
  SousTypeMessage    = (/NLDTCD,NSHTCD,NMBTMP/)
  Vertical_Unit_Flag = 11

! - remapage des descripteurs
    tconfig%iindice(007030) = tconfig%iindice(007001)
    tconfig%iindice(012101) = tconfig%iindice(012001)
    tconfig%iindice(012103) = tconfig%iindice(012003)
    tconfig%iindice(031002) = tconfig%iindice(031001)

  CALL Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('TEMP_OLD',1,zhook_handle)

END SUBROUTINE Temp_old
!**************************************************************************************************
! Subroutine/Function | temps_old
! Source Filename     | bator_decodbufr_mod.F90
! Author              | E. Whelan (METIE)
! Creation Date       | 05/05/2016
!--------------------------------------------------------------------------------------------------
! Description : temp (309196)
!--------------------------------------------------------------------------------------------------
! History :
!**************************************************************************************************
SUBROUTINE Temps_old(kobs,kw,kel,kfic,tconfig,TabSlots,iterr)

  TYPE(TDate),DIMENSION(:),INTENT(IN)              :: TabSlots
  INTEGER(KIND=jpim), INTENT(INOUT)                :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)                :: kw
  INTEGER(kind=jpim), INTENT(IN)                   :: kel, kfic
  TYPE(bufrfileconfig), INTENT(INOUT)              :: tconfig
  INTEGER(KIND=jpim), DIMENSION(50), INTENT(INOUT) :: iterr
  INTEGER(KIND=jpim), DIMENSION(3)                 :: SousTypeMessage
  INTEGER(KIND=jpim)                               :: iobs0, IdRadiosonde, Vertical_Unit_Flag, TypeMessage
  INTEGER(KIND=jpib)                               :: iw0
  REAL(KIND=jprb)                                  :: zhook_handle

  IF (lhook) CALL Dr_Hook('TEMPS_OLD',0,zhook_handle)

  IdRadiosonde       = 255
  TypeMessage        = 5
  SousTypeMessage    = (/NLDTCD,NSHTCD,NTDROP/)
  Vertical_Unit_Flag = 11

! - remapage des descripteurs
    tconfig%iindice(005001) = tconfig%iindice(005002)
    tconfig%iindice(006001) = tconfig%iindice(006002)
    tconfig%iindice(007030) = tconfig%iindice(007001)
    tconfig%iindice(012101) = tconfig%iindice(012001)
    tconfig%iindice(012103) = tconfig%iindice(012003)
    tconfig%iindice(031002) = tconfig%iindice(031001)

  CALL Radiosondage(kobs,kw,kel,kfic,tconfig,iterr,IdRadiosonde,TypeMessage,SousTypeMessage,Vertical_Unit_Flag,TabSlots)

  IF (lhook) CALL Dr_Hook('TEMOS_OLD',1,zhook_handle)

END SUBROUTINE Temps_old
#endif
=======
    IF(values(j*kel+tconfig%iindice(011001)+jump3) /= rabsi .AND. values(j*kel+tconfig%iindice(011002)+jump3) /= rabsi) THEN
      dd = NINT(values(j*kel+tconfig%iindice(011001)+jump3))
      ff = values(j*kel+tconfig%iindice(011002)+jump3)
      kw = kw + 1
      zwagon(kw,1) = 41
      zwagon(kw,2) = Pres
      zwagon(kw,3) = ff
      zwagon(kw,4) = dd
      zwagon(kw,5) = 2048
      IF (values(j*kel+tconfig%iindice(011001)+jump3) == 0 .AND. values(j*kel+tconfig%iindice(011002)+jump3) > 0) kw = kw - 1
    ENDIF
!FGFG
!print *, "dd : ",j*kel+tconfig%iindice(011001)+jump3," = ",dd
!print *, "ff : ",j*kel+tconfig%iindice(011002)+jump3," = ",ff
!FGFG

! --- recuperation et controle de la couche de neige
    IF (tconfig%iindice(013013) /= -1) THEN
      snow = rabso
      IF (values(j*kel+tconfig%iindice(013013)+jump1) /= rabsi) THEN
        snow = values(j*kel+tconfig%iindice(013013)+jump1)
        kw = kw + 1
        zwagon(kw,1) = 92
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = snow
        zwagon(kw,5) = 2048
      ENDIF
!FGFG
!print *, "snow : ",j*kel+tconfig%iindice(013013)+jump1," = ",snow
!FGFG
    ENDIF

! --- recuperation et controle de Tmer
    IF (tconfig%iindice(022043) /= -1) THEN
      tmer = rabso
      IF (values(j*kel+tconfig%iindice(022043)+jump2) /= rabsi) THEN
        tmer = values(j*kel+tconfig%iindice(022043)+jump2)
        kw = kw + 1
        zwagon(kw,1) = 11
        zwagon(kw,2) = Pres
        zwagon(kw,3) = rabso
        zwagon(kw,4) = tmer
        zwagon(kw,5) = 2048
!        print *, "on a une temperature de surface de mer"
      ENDIF
!FGFG
!print *, "tmer : ",j*kel+tconfig%iindice(022043)+jump2," = ",tmer
!FGFG
    ENDIF

! --- recuperation et controle des precipitations (6 12 3 24 hh)
    t_rr(:,:) = rabsi
    IF (tconfig%iindice(013023) /= -1) THEN
      IF (values(j*kel+tconfig%iindice(013023)) /= rabsi .AND. values(j*kel+tconfig%iindice(013023)) /= -0.1_jprd) THEN
        t_rr(4,2) = 86400.
        t_rr(4,1) = values(j*kel+tconfig%iindice(013023))
      ENDIF
!FGFG
!print *, "R24 : ",j*kel+tconfig%iindice(013023)," = ",t_rr(4,1)
!FGFG
    ENDIF
    DO i=0,(iter_rr-1)
      IF (values(j*kel+tconfig%iindice(004024)+jump5+i*2) /= rabsi .and. &
        & values(j*kel+tconfig%iindice(013011)+jump5+i*2) /= -0.1_jprd) THEN
        SELECT CASE (NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2)))
        CASE (-6)
          t_rr(1,2) = 21600.
          t_rr(1,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-12)
          t_rr(2,2) = 43200.
          t_rr(2,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-3)
          t_rr(3,2) = 10800.
          t_rr(3,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-24)
          t_rr(4,2) = 86400.
          t_rr(4,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (-60)
          t_rr(5,2) = ABS(NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2)))*60.
          t_rr(5,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        CASE (0)
          iterr(11) = iterr(11) + 1
          print *, "incorrect Time period for RR rejected : ",clsid(kobs)(1:8), &
                 & NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2))
        CASE DEFAULT
          t_rr(5,2) = ABS(NINT(values(j*kel+tconfig%iindice(004024)+jump5+i*2)))*3600.
          t_rr(5,1) = values(j*kel+tconfig%iindice(013011)+jump5+i*2)
        END SELECT
      ENDIF
!FGFG
!print *, "dRR : ",j*kel+tconfig%iindice(004024)+jump5+i*2," = ",values(j*kel+tconfig%iindice(004024)+jump5+i*2)
!print *, "RR : ", j*kel+tconfig%iindice(013011)+jump5+i*2," = ",values(j*kel+tconfig%iindice(013011)+jump5+i*2)
!FGFG
    ENDDO
    DO i=1,5
      IF (t_rr(i,1) /= rabsi) THEN
        kw = kw + 1
        zwagon(kw,1) = 80
        zwagon(kw,2) = Pres
        zwagon(kw,3) = t_rr(i,2)
        zwagon(kw,4) = t_rr(i,1)
        zwagon(kw,5) = 2048
        EXIT
      ENDIF
    ENDDO
  ENDIF

  IF (lhook) CALL Dr_Hook('SYNOPTAC',1,zhook_handle)

END SUBROUTINE SynopTac
#endif


!**************************************************************************************************
! Subroutine/Function | POST_BAY
! Source Filename     | bator_decodbufr_mod.F90
! Author              | f.Duruisseau (CNRM/GMAP/OBS)
! Creation Date       | 18/07/2017
!--------------------------------------------------------------------------------------------------
! Description : Append space storage for retrieved observations (BAYRAD)
!--------------------------------------------------------------------------------------------------
! History : 
!**************************************************************************************************
SUBROUTINE POST_BAY(t_select,kprevobs,kprevw,kobs,kw)
  TYPE(SATOBSSEL),DIMENSION(-1:NMxSat), INTENT(IN) :: t_select
  INTEGER(KIND=jpim), INTENT(IN)      :: kprevobs
  INTEGER(KIND=jpib), INTENT(IN)      :: kprevw
  INTEGER(KIND=jpim), INTENT(INOUT)   :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT)   :: kw
  !
  INTEGER(KIND=jpib)                  :: NWOLD, NbPl, Nmod_lev, NBW0, NsatBay,NVarno
  INTEGER(KIND=jpib)                  :: kw0, IPl, ji, js, jc, jo, kwold, kobs0, jind(1), ISAT, jvarno
  INTEGER(KIND=jpib),allocatable      :: VarnoL(:)
  INTEGER(KIND=jpim),allocatable      :: ISAT_IND(:), INEWAG(:)
  REAL(KIND=jprb),allocatable         :: PresLev(:), ZWAGOLD(:,:), ZWAPPEND(:,:,:), ZINDICE(:)
  REAL(KIND=jprb)                     :: zhook_handle
  
  IF (lhook) CALL Dr_Hook('POST_BAY',0,zhook_handle)
  
  !WRITE(batout,*) ' in POST_BAY'
  
  !
  NWOLD = kw - kprevw ! nb wagons
  
  NsatBay = COUNT(t_select(:)%BAYRAD .EQV. .TRUE.) ! nb de sats
  
  !WRITE(batout,*) 'NsatBay ', NsatBay
  
  IF ((NsatBay >0) .AND. (NWOLD >0)) THEN
    
    ALLOCATE(ZWAPPEND(NsatBay, 5000, SIZE(ZWAGON, 2)))
    ALLOCATE(INEWAG(NsatBay))
    ALLOCATE(ISAT_IND(NsatBay))
    ALLOCATE(ZINDICE(NsatBay))
    
    ji = 0
    DO js=-1,NMxSat
      IF (t_select(js)%BAYRAD) THEN
        ji = ji + 1
        ISAT_IND(ji) = js
        !ZINDICE(ji)  = ji
      ENDIF
    ENDDO
    !WRITE(batout,*) 'ISAT_IND ', ISAT_IND
    !WRITE(batout,*) 'ZINDICE ', ZINDICE
    DO js=1,NsatBay
    
      NbPl = COUNT(t_select(ISAT_IND(js))%BAYRADPRES(:)>0)
      ALLOCATE(PresLev(NbPl))
      Nmod_lev = t_select(ISAT_IND(js))%NLEVEXP
      
      WHERE(t_select(ISAT_IND(js))%BAYRADPRES(:)>0)
        PresLev(:) = t_select(ISAT_IND(js))%BAYRADPRES
      ENDWHERE
      
      NVarno = COUNT(t_select(ISAT_IND(js))%VARNOLIST(:)>0)
      ALLOCATE(VarnoL(Nvarno))
      
      WHERE(t_select(ISAT_IND(js))%VARNOLIST(:)>0)
        VarnoL(:) = t_select(ISAT_IND(js))%VARNOLIST
      ENDWHERE
      
      ! create data to append
      INEWAG(js) = 2*NbPl
      IF (t_select(ISAT_IND(js))%BAYRADEXP) INEWAG(js) = INEWAG(js) + 9*Nmod_lev + 51
      
      !ALLOCATE(ZWAPPEND(INEWAG, SIZE(ZWAGON, 2)))
      
      kw0 = 0
      
      DO jvarno=1,NVarno ! varno loop
        
        IPl = 0
        DO jc=1,NbPl
          kw0                = kw0 + 1
          IPl                = IPl + 1
          ZWAPPEND(js,kw0,1) = VarnoL(jvarno)  ! T, Q, RH... (2, 7, 29...)
          ZWAPPEND(js,kw0,2) = PresLev(IPl)    ! Pressure levels
          ZWAPPEND(js,kw0,4) = -999.0_jprb
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
      ENDDO
      DEALLOCATE(PresLev)
      DEALLOCATE(VarnoL)
      
      ! ------------------ For experimental data  
      IF (t_select(ISAT_IND(js))%BAYRADEXP) THEN
        
        DO jc=kw0+1,kw0+Nmod_lev
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 901
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! temperatures
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 902
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! humidite specifique
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev !187,276
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 903
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! CL bay
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev !277,366
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 904
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! CI bay
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev !367,456
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 905
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! CC bay
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev !457,546
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 906
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! CR bay
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev !547,636
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 907
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! CS bay
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 908
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! CG bay
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        
        DO jc=kw0+1,kw0+Nmod_lev+1
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 909
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! half level pressure
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
        !!
        DO jc=kw0+1,kw0+50 !1267,1284
          kw0                = kw0 + 1
          ZWAPPEND(js,kw0,1) = 950
          ZWAPPEND(js,kw0,2) = jc    ! numero de canal
          ZWAPPEND(js,kw0,4) = -999.0_jprb                                                  ! Tb bay+surf param...
          ZWAPPEND(js,kw0,5) = zwagon(kprevw+1,5)
        ENDDO
  
      ENDIF !---end exp data
      
    ENDDO
    
    ! Append new data
    
    ALLOCATE(ZWAGOLD(NWOLD, SIZE(ZWAGON, 2)))
    
    ZWAGOLD(:, :) = ZWAGON(kprevw+1:kw, :)
    
    kw0   = 0
    kwold = 0
    kobs0 = 0
    DO jo=kprevobs+1, kobs
      
      NBW0 = ZENT(jo,NCINLV)
      
      IF (NBW0 >0) THEN
        
        kobs0 = kobs0 + 1
        
        zwagon(kprevw+kw0+1:kprevw+kw0+NBW0, :)   = ZWAGOLD(kwold+1:kwold+NBW0, :)
        
        kw0   = kw0   + NBW0
        kwold = kwold + NBW0
        
        ZENT(jo,NCINLV) = NBW0
        
        READ(clsid(jo), '(I8)') ISAT
        !WRITE(batout,*) 'ISAT ', ISAT
        IF (t_select(ISAT)%BAYRAD) THEN
          jind(:) = 1000
          jind=MINLOC(ABS(ISAT_IND(:) - ISAT))
          
          zwagon(kprevw+kw0+1:kprevw+kw0+INEWAG(jind(1)), :) = ZWAPPEND(jind(1),1:INEWAG(jind(1)), :)
          
          kw0   = kw0   + INEWAG(jind(1))
          
          ZENT(jo,NCINLV) = ZENT(jo,NCINLV) + INEWAG(jind(1))
        ENDIF
        
      ENDIF
      !WRITE(batout,*) 'FAB8 jo clsid nw ', jo, ISAT, ZENT(jo,NCINLV)
    ENDDO
    
    DEALLOCATE(ZWAGOLD, ZWAPPEND, INEWAG, ISAT_IND)
    
    !WRITE(batout,*) 'FAB8 end POST_BAY, kobs, kobs0, NBW0, kw0, kprevw, kw av', kobs, kobs0, NBW0, kw0, kprevw, kw
    
    kw = kprevw + kw0
    
  ENDIF
  
  
  IF (lhook) CALL Dr_Hook('POST_BAY',1,zhook_handle)

END SUBROUTINE POST_BAY
>>>>>>> mf-CY46T1_bf.02

END MODULE BATOR_DECODBUFR_MOD
