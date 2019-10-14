MODULE BATOR_ECRITURES_MOD

USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE YOMHOOK, ONLY  : LHOOK, DR_HOOK
USE PARDIMO, ONLY  : JPNOTP
USE PARERSCA, ONLY : JPAMETOPA,JPAMETOPB,JPAMETOPC, &
<<<<<<< HEAD
                   & JPOOCEANSAT2,JPHHY2A,JPRISS,JPOSCATSAT1
USE YOMCMA, ONLY   : NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMCOCTP, ONLY : NGTHRB, NSATOB, NSATEM, NSYNOP, NRADAR, NPGPS, &
                   & NPILOT, NTEMP, NDRIBU, NSTB87, NSCATT, NSHSCD, NATSHS, NSSMI , NLIMB, &
                   & NBSSCD, &
                   & NWPPCD, NEWPPCD, NDWLPCD, NSHRED, NABSCD, NAIREP, NPAOB, MSQBYCTP,&
                   & NSCAT3 ,NSCAT6, NMDEHS, NLIDAR
=======
                   & JPOOCEANSAT2,JPHHY2A,JPRISS,JPOSCATSAT1,JPOOCEANSAT3, &
                   & JPFCFOSAT,JPHHY2B,JPWFY3E
USE YOMCMA, ONLY   : NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMCOCTP, ONLY : NGTHRB, NSATOB, NSATEM, NSYNOP, NRADAR, NPGPS, &
                   & NPILOT, NTEMP, NDRIBU, NSTB87, NSCATT, NSHSCD, NATSHS, NSSMI , NLIMB, &
                   & NWPPCD, NEWPPCD, NDWLPCD, NSHRED, NABSCD, NAIREP, NPAOB, MSQBYCTP, &
                   & NSCAT3 ,NSCAT6, NLIDAR, &
! the following ones are only used by HIRLAM
                   & NMDEHS
!end of HIRLAM use
>>>>>>> mf-CY46T1_bf.02
USE YOMDB
USE CONTEXT, ONLY  : mctx_debug_proc
USE YOMERSCA, ONLY : ASCAT_XYGRID
USE YOMCST, ONLY   : RD, RG
! plus de table hdr
!USE YOMCMDDR, ONLY : NCD1OT, NCD1OD, NCD1TO, NCD1NUP, NCD1TSL_NUMSLOTS, &
!                   & NCD1SOH, NCD11DL, NCD11DV, NCD11DS, NCD11DLS, NCD11DVS, NCD11DSS, &
!                   & NLENCD1, NLENCD2, NCD1NL, NCD1LN, NCD2LND, NCD1TSL_INIT_DATE, &
!                   & NCD1TSL_INIT_TIME, NCD1TSL_END_DATE, NCD1TSL_END_TIME, NCD1TSL_WORDS, &
!                   & NCD1TSL_TIMESLOT_NO, NCD1DR, NTSL_STEPSIZE
USE BATOR_MODULE
USE BATOR_INIT_MOD
USE BATOR_UTIL_MOD
USE BATOR_SAISIES_MOD
USE BATOR_POOL_BALANCE_MOD
USE VARNO_MODULE, ONLY : VARNO
USE RANDOM_NUMBERS_MIX
USE BATOR_DATETIME_MOD, ONLY : TDate,ReturnDateArray

IMPLICIT NONE

#include "getatdb.intfb.h"
#include "putatdb.intfb.h"
#include "getdb.intfb.h"
#include "putdb.intfb.h"

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes
!     bator_ecrloco
!     bator_ecrbody
!     bator_ecrerrstat
!     bator_ecrupdate
!     bator_divers
!     bator_tables_sat
!=============================================================

CONTAINS

SUBROUTINE bator_ecrloco(kpool,KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KTNBDATA : nb de donnees
!  modif F. GUILLAUME : trancodage du node en int (ODIM) pour
!                       tables RADAR_STATION et SAT
!-------------------------------------------------------------

#include "bator_fonction.func.h"

  INTEGER(KIND=JPIM),INTENT(IN)                             :: KPOOL
  INTEGER(KIND=JPIM),DIMENSION(INBPOOL,JPNOTP,12),INTENT(IN) :: KTNBDATA
  INTEGER(KIND=JPIM)                                        :: jobs, j, josat, joconv, icodmes, iotp,&
                                                             & isat, ident, iprod, iprodsec
  INTEGER(KIND=JPIM)                                        :: igroupid, isensor, ireportype, isatinst
  INTEGER(KIND=JPIM)                                        :: irfl, jcq, id, istd, iamend,&
                                                             & itypcol, inbosat, inlv, iret, &
                                                             & inboconv
  INTEGER(KIND=JPIM)                                        :: OdimConvert,tampon    ! trancodage node en int (ODIM)
  INTEGER(KIND=JPIM)                                        :: jobsaeo ,jrow !aeolus cooking
  INTEGER(KIND=JPIM),DIMENSION(5)                           :: icq, ihandle
  INTEGER(KIND=JPIM),DIMENSION(3)                           :: info
  INTEGER(KIND=JPIM)                                        :: jb
  INTEGER(KIND=JPIM),ALLOCATABLE                            :: iobs_glob(:)
  REAL(KIND=JPRD)                                            :: ZHOOK_HANDLE

#include "openmp_obs.h"

  IF (LHOOK) CALL DR_HOOK('BATOR_ECRLOCO',0,ZHOOK_HANDLE)
  info(:)  = 0
  inbosat  = 0
  inboconv = 0

  ALLOCATE(iobs_glob(pool_balance_nobs(kpool)))
  iobs_glob(:) = pool_balance_iobs_loc2global(kpool)

! - I -  initialisation table HDR
!=========================================================
  info(1) = pool_balance_nobs(kpool)
  info(2) = NUMPOOL
  CALL getatdb('@HDR',-1,info,2)  ! allocate ROBHDR
  IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table HDR : ROBHDR(',info(1),',',UBOUND(ROBHDR,2),')'
  DO j=1,pool_balance_nobs(kpool)
    jobs    = iobs_glob(j)
    iotp    = INT(ZENT(jobs,NCIOTP))
    icodmes = INT(ZDATALOC(jobs,2))

! - 1 -  initialisation valeurs constantes de la loco
!---------------------------------------------------------
    ROBHDR(j,:)                   = 0
    ROBHDR(j,MDBOTP)              = INT(ZENT(jobs,NCIOTP)) ! pk2int:obstype@hdr
    IF (iotp == NSATOB) ROBHDR(j,MDB_SUBTYPE_AT_HDR) = INT(ZENT(jobs,NCIOCH))/10000000
    ROBHDR(j,MDBDAT)              = INT(ZENT(jobs,NCIDAT)) ! YYYYMMDD:date@hdr
    ROBHDR(j,MDBETM)              = INT(ZENT(jobs,NCIETM)) ! HHMMSS:time@hdr
    ROBHDR(j,MLNK_HDR2BODY(2))    = ZDATALOC(jobs,1)
    ROBHDR(j,MLNK_HDR2ERRSTAT(2)) = ZDATALOC(jobs,1)
    ROBHDR(j,MDBRST)              = 0.0_JPRD             ! STATUS_t:status@hdr
    ROBHDR(j,MDBREV1)             = 0.0_JPRD             ! REPORT_EVENT1_t:event1@hdr
    ROBHDR(j,MDBRBLE)             = 0.0_JPRD             ! REPORT_BLACKLIST_t:blacklist@hdr
    ROBHDR(j,MDBBOX)              = NABSO                ! pk9int:sortbox@hdr

    ROBHDR(j,MDBSID)  = TRANSFER(CLSID(jobs),ROBHDR(j,MDBSID)) ! string:statid@hdr

    ROBHDR(j,MDBLAT)  = ZENT(jobs,NCILAT) * RADIANS   ! real8:lat@hdr
    ROBHDR(j,MDBLON)  = ZENT(jobs,NCILON) * RADIANS   ! real8:lon@hdr
    ROBHDR(j,MDBALT)  = ZENT(jobs,NCIALT)  ! pk9real:stalt@hd
!    ROBHDR(j,MDBMOR)  = RABSO                                                 ! cf orography@modsurf MDB_OROGRAPHY
    ROBHDR(j,MDBTLA)  = RABSO
    ROBHDR(j,MDBTLO)  = RABSO
!    ROBHDR(j,MDBINS)  = NABSO                                                 ! instspec@hdr disparu
    ROBHDR(j,MDBREV2) = 0.0_JPRD
    IF ( iotp==NSCATT .OR. ANY(icodmes==(/NGTHRB,NSTB87,NDWLPCD/)) ) THEN
      ROBHDR(j,MDBSSIA) = INT(ZDATALOC(jobs,8))       ! sensor@hdr
    ELSEIF (icodmes == NSSMI) THEN
      ROBHDR(j,MDBSSIA) = 6
    ELSEIF (iotp == NLIMB .and. icodmes == NGPSRO) then
      ROBHDR(j,MDBSSIA) = INT(ZDATALOC(jobs,8))       ! sensor@hdr
    ENDIF
    IF (icodmes==NDWLPCD) THEN 
<<<<<<< HEAD
    ROBHDR(j,MDBRST)              =  ZENTSUP(jobs,7)     ! STATUS_t:report_status@hdr
    ROBHDR(j,MDBREV1)             =  ZENTSUP(jobs,8)     ! report_event1@hdr     
=======
      ROBHDR(j,MDBRST)              =  ZENTSUP(jobs,7)     ! STATUS_t:report_status@hdr
      ROBHDR(j,MDBREV1)             =  ZENTSUP(jobs,8)     ! report_event1@hdr     
>>>>>>> mf-CY46T1_bf.02
    ENDIF
    IF ((iotp == NSYNOP).and.((icodmes >= NSHSCD).AND.(icodmes <= NATSHS).OR.icodmes == NBSSCD)) then !ship  !*DP*
      IF (ZENT(jobs,NCIALT) > 0) ROBHDR(j,MDBALT) = RABSO
    ENDIF

    select case (iotp)
    case (1,2,4,5,6,8,12) ! conventional data
      isat = NABSO
      isensor = NABSO
      CALL map_mfids(igroupid, isat, iotp, icodmes, isensor, ireportype, isatinst)
    case (3,7,9,10,15)        ! satellite data
      isensor = INT(ZDATALOC(jobs,8))
      read(CLSID(jobs),'(i8)')  isat
      CALL map_mfids(igroupid, isat, iotp, icodmes, isensor, ireportype, isatinst)
    case default           ! unknown type of data
      igroupid   = NABSO
      ireportype = NABSO
!      write(batout,'("WARNING -- ",I2," iotp unknown. call to map_mfids() skipped.")') iotp
    end select

    ROBHDR(j,MDB_GROUPID_AT_HDR)   = igroupid
    ROBHDR(j,MDB_REPORTYPE_AT_HDR) = ireportype
!FGFG
    ROBHDR(j,MDB_BUFRTYPE_AT_HDR) = ZENT(jobs,NCIRLN)
!FGFG
    !ROBHDR(josat,MDB_SATINST_AT_SAT) = isatinst

!*DP*  -> lecture dans @sat quand utilisation
!*DP*     IF ( ANY(iotp==(/NSATOB,NSATEM,NSCATT,NRADAR/)) .OR. &
!*DP*       & icodmes == NDWLPCD ) THEN
!*DP*      READ(CLSID(jobs),'(i8)')  isat
!*DP*      ROBHDR(j,MDB_IDENT_AT_HDR) = isat        ! ident@hdr  disparu
!*DP*    ENDIF

!VERIF    IF ((icodmes == NGTHRB).AND.(INT(ZDATALOC(jobs,8)) == 11)) THEN  ! airs
!VERIF      IF (ZENTSUP(jobs,2)<NABSO) ROBHDR(j,MDB_SUBTYPE_AT_HDR) = ZENTSUP(jobs,2) ! numero orbite  xx provisoire xx
!VERIF      IF (ZENTSUP(jobs,4)<NABSO) ROBHDR(j,MDBBOX) = ZENTSUP(jobs,4)             ! numero paquet  xx provisoire xx
!VERIF      ROBHDR(j,MDBINS) = ZENTSUP(jobs,8)                                       ! instspec@hdr disparu
!VERIF    ENDIF

!FG  n'existe plus (voir table sat ??)
!FG    IF ( icodmes == NDWLPCD ) THEN
!FG      ROBHDR(j,MDB_SATINST_AT_HDR) = ZENTSUP(jobs,2)
!FG      ROBHDR(j,MDB_SONDE_TYPE_AT_HDR) = ZENTSUP(jobs,3)
!FG    ENDIF

! - I.2 - saisie des valeurs complexes de la loco
!--------------------------------------------------------

! - I.2.1 - caracteristique de l'obs NCMOCH
!.........................................................
    ROBHDR(j,MDB_CODETYPE_AT_HDR) =  ZDATALOC(jobs,2)    ! ex OBSCHAR_t:obschar@hdr
    IF (icodmes == NPGPS) ROBHDR(j,MDB_SUBTYPE_AT_HDR) = ZDATALOC(jobs,2)
    ROBHDR(j,MDB_INSTTYPE_AT_HDR) =  ZDATALOC(jobs,3)
    ROBHDR(j,MDB_RETRTYPE_AT_HDR) =  ZDATALOC(jobs,4)
    ROBHDR(j,MDB_AREATYPE_AT_HDR) =  ZDATALOC(jobs,5)

! - I.2.2 - codes qualite NCMRFL
!.........................................................
    irfl   = 0
    icq(1) = MOD(INT(ZENT(jobs,NCIRFL)) , 10)
    icq(2) = MOD(INT(ZENT(jobs,NCIRFL))/10 , 10)
    icq(3) = MOD(INT(ZENT(jobs,NCIRFL))/100 , 10)
    icq(4) = MOD(INT(ZENT(jobs,NCIRFL))/1000 , 10)
    icq(5) = MOD(INT(ZENT(jobs,NCIRFL))/10000 , 10)
    DO jcq=1,5
      id    = (jcq-1)*6
      irfl  = KBITEC(irfl,0,id+1)
      irfl  = KBITEC(irfl,0,id+2)
      irfl  = KBITEC(irfl,0,id+3)
      irfl  = KBITEC(irfl,icq(jcq),id+4)
      irfl  = KBITEC(irfl,0,id+6)
    ENDDO
    ROBHDR(j,MDBRFL) = irfl     ! REPORT_RDBFLAG_t:rdbflag@hdr

! - I.2.3 - code propre au site de production NCMSTD
!.........................................................
    istd    = 0
    IF (INT(ZENT(jobs,NCISTD)) == RABSO) ZENT(jobs,NCISTD) = 0
    iamend  = MOD(INT(ZENT(jobs,NCISTD)) , 1000)
    itypcol = MOD(INT(ZENT(jobs,NCISTD))/1000 , 100)
    istd    = KBITEC(istd,iamend,1)
    istd    = KBITEC(istd,itypcol,5)
    ROBHDR(j,MDBSTD) = istd     ! pk9int:sitedep@hdr

! - I.2.4 - init odb MLNK_HDR2SAT(2)
!-----------------------------------------
!*DP*    IF ((icodmes == NGTHRB).OR.          &! atovs bruts ngthrb
!*DP*      & (icodmes == NDWLPCD).OR.         &!aeolus
!*DP*      & (iotp == NSCATT).OR.             &! scatt
!*DP*      & (icodmes == NSSMI ).OR.          &! ssmi
!*DP*      & (iotp == NSATOB).OR.             &! satob
!*DP*      & (iotp == NRADAR).OR.             &! radar
!*DP*      & (iotp == NLIMB)) THEN            ! limb

    IF ((ANY(iotp==(/NSCATT,NSATOB,NRADAR,NLIMB/))).OR. &
        (ANY(icodmes==(/NGTHRB,NDWLPCD,NSSMI/)))) THEN
      inbosat = inbosat + 1
      ROBHDR(j,MLNK_HDR2SAT(2)) = 1
    ENDIF

!*DP*  initialisation lien @conv
! - I.2.5 - init odb MLNK_HDR2CONV(2)
!-----------------------------------------
    if ( ANY(iotp==(/NSYNOP,NAIREP,NDRIBU,NTEMP,NPAOB/)) .OR. (iotp == NPILOT .AND. icodmes /= NDWLPCD)) THEN
      inboconv=inboconv+1
      ROBHDR(j,MLNK_HDR2CONV(2)) = 1
    endif

  ENDDO

! - I.2.6 - initialisation lien @modsurf
!........................................................
  do j=1, pool_balance_nobs(kpool)
    ROBHDR(j,MLNK_HDR2MODSURF(2)) = 1
  enddo

  CALL putatdb('@HDR',-1,info,2)

! - II -  creation/initialisation des tables  (getatdb)
!=========================================================
!*DP*
! - II.1 - creation/initialisation CONV
!........................................................
  if (inboconv > 0 ) then
    info(1) = inboconv
    info(2) = NUMPOOL
    CALL getatdb('@CONV',-1,info,2)  ! allocate SATHDR
    if (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table CONV : SATHDR(',info(1),',',UBOUND(SATHDR,2),')'
    joconv = 0
    inlv=0
    boucle_obs_conv : DO j=1,pool_balance_nobs(kpool)
      jobs    = iobs_glob(j)
      icodmes = INT(ZDATALOC(jobs,2))
      iotp    = INT(ZENT(jobs,NCIOTP))
      if ( ANY(iotp==(/NSYNOP,NAIREP,NDRIBU,NTEMP,NPILOT,NPAOB/)) ) then
        joconv  = joconv + 1
        SATHDR(joconv,MLNK_CONV2CONV_BODY(1))      = inlv
        inlv                                      = inlv + ZDATALOC(jobs,1)
        SATHDR(joconv,MLNK_CONV2CONV_BODY(2)) = ZDATALOC(jobs,1)
!*DP*  =0  // 37    RABSO mieux ?
        SATHDR(joconv,MDB_FLIGHT_PHASE_AT_CONV)=RABSO
        SATHDR(joconv,MDB_STATION_TYPE_AT_CONV)=RABSO
        SATHDR(joconv,MDB_SONDE_TYPE_AT_CONV)=RABSO
!*DP*  =0 pour airep  en cycle 37  initialisation implicite   RABSO en cycle 38
        SATHDR(joconv,MDB_ANEMOHT_AT_CONV) = RABSO
        SATHDR(joconv,MDB_BAROHT_AT_CONV) = RABSO
        SATHDR(joconv,MDB_COUNTRY_AT_CONV) = RABSO
        IF (iotp == NSYNOP) THEN
          IF (icodmes /= 110 .and. ZENT(jobs,NCIRLN) /= RABSO) SATHDR(joconv,MDB_COUNTRY_AT_CONV) = ZENTSUP(jobs,1)
          IF ((icodmes >= NSHSCD).AND.(icodmes <= NATSHS).OR.icodmes == NBSSCD) THEN   ! ship
            IF (ZENT(jobs,NCIALT) <= 0) THEN
              SATHDR(joconv,MDB_ANEMOHT_AT_CONV) = 24.
            ELSE
              SATHDR(joconv,MDB_ANEMOHT_AT_CONV) = ZENT(jobs,NCIALT)
            ENDIF
          ELSE
            SATHDR(joconv,MDB_ANEMOHT_AT_CONV) = 10
          ENDIF
        ENDIF
      endif
    ENDDO boucle_obs_conv
    CALL putatdb('@CONV',-1,info,2)
  endif

! - II.2 - creation SAT, SATOB, ATOVS, SCATT, SSMI, RADAR, LIMB, RADIANCE, AEOLUS
!................................................................
  IF (inbosat > 0 ) CALL bator_tables_sat(kpool,KTNBDATA,inbosat)

! - II.3 - creation/initialisation MODSURF
!........................................................
  info(1) = pool_balance_nobs(kpool)
  info(2) = NUMPOOL
  CALL getatdb('@MODSURF',-1,info,2)  ! allocate SATHDR
    SATHDR(:,MDB_OROGRAPHY)  = RABSO
  CALL putatdb('@MODSURF',-1,info,2)

! - II.4 - creation/initialisation RADAR_STATION
!........................................................
  IF (KTNBDATA(kpool,NRADAR,1) > 0) THEN
    info(1) = JPXRADS
    info(2) = NUMPOOL
    info(3) = NRADAR
    CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) THEN
      WRITE(BATOUT,*) 'SATHDR-radar : SATHDR(',UBOUND(SATHDR,1)-1, &
        & ',',UBOUND(SATHDR,2),')'
    ENDIF
!*DP*    josat       = 0
!x    SATHDR(:,:) = 0
    boucle_ref_radar : DO j=1,info(1)

      if (TREF_RADAR(j)%ident /= nabso) then
        SATHDR(j,MDB_IDENT_AT_RADAR_STATION) = TREF_RADAR(j)%ident
      else
        tampon = 0
        do OdimConvert=0,4
          call mvbits(iachar(TREF_RADAR(j)%type(4+OdimConvert:4+OdimConvert))-96,0,5,tampon,5*OdimConvert)
        enddo
        SATHDR(j,MDB_IDENT_AT_RADAR_STATION) = tampon
      endif
      SATHDR(j,MDB_TYPE_AT_RADAR_STATION) = TRANSFER(TREF_RADAR(j)%type,SATHDR(j,MDB_TYPE_AT_RADAR_STATION))
      SATHDR(j,MDB_LAT_AT_RADAR_STATION) = TREF_RADAR(j)%lat
      SATHDR(j,MDB_LON_AT_RADAR_STATION) = TREF_RADAR(j)%lon
      SATHDR(j,MDB_STALT_AT_RADAR_STATION) = TREF_RADAR(j)%stalt
      SATHDR(j,MDB_ANTENHT_AT_RADAR_STATION) = TREF_RADAR(j)%antenht
      SATHDR(j,MDB_BEAMWIDTH_AT_RADAR_STATION) = TREF_RADAR(j)%beamwidth
      SATHDR(j,MDB_FREQUENCY_AT_RADAR_STATION) = TREF_RADAR(j)%frequency
    ENDDO boucle_ref_radar
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

! - III -  initialisation des tables "SATHDR"  (partie optionnelle de la loco)
!                     getdb BATOR_HDR
!                     -> initialiser offset du lien
!=============================================================================

! - III.1 - SATOB tables sat,satob
!.........................................................
  IF (KTNBDATA(kpool,NSATOB,1)  > 0) THEN
    iret    = 0
    info(:) = 0
    CALL getdb('BATOR_HDR',1,iret,info,0,-1,-1,kpool,-1,-1,-1)
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr NSATOB : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat = 0
    boucle_obs_satob : DO j=1,pool_balance_nobs(kpool)
      jobs    = iobs_glob(j)
      icodmes = INT(ZDATALOC(jobs,2))
      iotp    = INT(ZENT(jobs,NCIOTP))
      IF (iotp /= NSATOB) CYCLE boucle_obs_satob
      iprod                                               = INT(ZDATALOC(jobs,3))
      iprodsec                                            = INT(ZDATALOC(jobs,9))
      isensor                                             = INT(ZDATALOC(jobs,8))
      josat                                               = josat + 1
      ROBHDR(josat,MDBSBCMM)                              = NABSO  ! comp_method@satob
      ROBHDR(josat,MDBSBIUP)                              = NABSO  ! instdata@satob
      ROBHDR(josat,MDB_QI_FC_AT_SATOB)                    = RABSO
      ROBHDR(josat,MDB_RFF_AT_SATOB)                      = RABSO
      ROBHDR(josat,MDB_QI_NOFC_AT_SATOB)                  = RABSO
      ROBHDR(josat,MDB_EE_AT_SATOB)                       = RABSO
      ROBHDR(josat,MDBSBDPT)                              = NABSO
      ROBHDR(josat,MDB_CHAN_FREQ_AT_SATOB)                = RABSO
      ROBHDR(josat,MDB_TB_AT_SATOB)                       = RABSO
      ROBHDR(josat,MDB_ZENITH_AT_SAT)                     = RABSO
      ROBHDR(josat,MDB_SEGMENT_SIZE_X_AT_SATOB)           = RABSO
      ROBHDR(josat,MDB_SEGMENT_SIZE_Y_AT_SATOB)           = RABSO
      ROBHDR(josat,MDB_HEIGHT_ASSIGNMENT_METHOD_AT_SATOB) = NABSO
      ROBHDR(josat,MDB_TRACER_CORRELATION_METHOD_AT_SATOB) = NABSO
      ROBHDR(josat,MDB_LAND_SEA_AT_SATOB)                 = NABSO
      READ(CLSID(jobs),'(i8)') isat
      ROBHDR(josat,MDB_SATID_AT_SAT)         = isat      ! satellite_identifier@sat
      ROBHDR(josat,MDB_GEN_CENTRE_AT_SAT)    = iprod     ! gen_centre@sat
      ROBHDR(josat,MDB_GEN_SUBCENTRE_AT_SAT) = iprodsec  ! gen_subcentre@sat
      CALL map_mfids(igroupid, isat, iotp, icodmes, isensor, ireportype, isatinst)
      ROBHDR(josat,MDB_SATINST_AT_SAT)       = isatinst
      IF (iprodsec > 0_jpim) THEN                        ! datastream@sat
        ROBHDR(josat,MDB_DATASTREAM_AT_SAT) = 1_jpim
      ELSE
        ROBHDR(josat,MDB_DATASTREAM_AT_SAT) = 0_jpim
      ENDIF
      IF (icodmes == NSTB87) THEN
        ROBHDR(josat,MDB_QI_FC_AT_SATOB) = ZENTSUP(jobs,1)   ! mdb_qi_fc_at_satob   - qi_fc@satob
        ROBHDR(josat,MDB_RFF_AT_SATOB) = ZENTSUP(jobs,2)     ! mdb_rff_at_satob     - rff@satob
        ROBHDR(josat,MDB_QI_NOFC_AT_SATOB) = ZENTSUP(jobs,3) ! mdb_qi_nofc_at_satob - qi_nofc@satob
        ROBHDR(josat,MDB_EE_AT_SATOB) = ZENTSUP(jobs,4) ! mdb_ee_at_satob - ee@satob
        ROBHDR(josat,MDBSBDPT) = ZENTSUP(jobs,5)     ! mdbsbdpt - dataproc@satob
          ROBHDR(josat,MDBSBCMM)                              = ZENTSUP(jobs, 6)    ! comp_method@satob - bufr
          ROBHDR(josat,MDB_CHAN_FREQ_AT_SATOB)                = ZENTSUP(jobs, 7)    ! chan_freq@satob
          ROBHDR(josat,MDB_TB_AT_SATOB)                       = ZENTSUP(jobs, 8)    ! tb@satob
          ROBHDR(josat,MDB_ZENITH_AT_SAT)                     = ZENTSUP(jobs, 9)    ! zenith@sat
          ROBHDR(josat,MDB_SEGMENT_SIZE_X_AT_SATOB)           = ZENTSUP(jobs,10)    ! segment_size_x@satob
          ROBHDR(josat,MDB_SEGMENT_SIZE_Y_AT_SATOB)           = ZENTSUP(jobs,11)    ! segment_size_y@satob
          ROBHDR(josat,MDBSBIUP)                              = ZENTSUP(jobs,12)    ! instdata@satob
          ROBHDR(josat,MDB_HEIGHT_ASSIGNMENT_METHOD_AT_SATOB) = ZENTSUP(jobs,13)
          ROBHDR(josat,MDB_TRACER_CORRELATION_METHOD_AT_SATOB) = ZENTSUP(jobs,14)   ! tracer_correlation@satob
          ROBHDR(josat,MDB_LAND_SEA_AT_SATOB)                 = ZENTSUP(jobs,15)    ! land_sea@satob a/c 36r3
      ENDIF
    ENDDO boucle_obs_satob
    CALL putdb('BATOR_HDR',1,iret,info,0)
  ENDIF

! - III.2 - atovs - donnees brutes  NGTHRB  (tables sat, radiance)
!........................................................................
  IF (KTNBDATA(kpool,NSATEM,2)+KTNBDATA(kpool,NSATEM,3) > 0) THEN
    iret    = 0
    info(:) = 0
    CALL getdb('BATOR_HDR',2,iret,info,0,-1,-1,kpool,-1,-1,-1)
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr NSATEM/NGTHRB : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat = 0
    inlv  = 0
    boucle_obs_ngthrb : DO j=1,pool_balance_nobs(kpool)
      jobs    = iobs_glob(j)
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NGTHRB) CYCLE boucle_obs_ngthrb
      READ(CLSID(jobs),'(i8)') isat
      iprod    = INT(ZDATALOC(jobs,3))
      iprodsec = INT(ZDATALOC(jobs,9))
      isensor  = INT(ZDATALOC(jobs,8))
      josat                                  = josat + 1
      ROBHDR(josat,MLNK_RADIANCE2RADIANCE_BODY(1))  = inlv
      inlv                                          = inlv + ZDATALOC(jobs,1)
      ROBHDR(josat,MLNK_RADIANCE2RADIANCE_BODY(2))  = ZDATALOC(jobs,1)
!     ROBHDR(josat,MLNK_ATOVS2ATOVS_PRED(1)) = josat - 1
!     ROBHDR(josat,MLNK_ATOVS2ATOVS_PRED(2)) = 1          ! table atovs_body disparue
      ROBHDR(josat,MDB_SATID_AT_SAT)         = isat       ! satellite_identifier@sat
      ROBHDR(josat,MDB_GEN_CENTRE_AT_SAT)    = iprod      ! gen_centre@sat
      ROBHDR(josat,MDB_GEN_SUBCENTRE_AT_SAT) = iprodsec   ! gen_subcentre@sat
      CALL map_mfids(igroupid, isat, iotp, icodmes, isensor, ireportype, isatinst)
      ROBHDR(josat,MDB_SATINST_AT_SAT)       = isatinst
      SELECT CASE (INT(ZDATALOC(jobs,8)))
      CASE DEFAULT
!        SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! mdbstha - station_height@atovs -> disparu
!        SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,6)    ! mdbsaza - zenith@atovs -> zenith@sat
!        SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,3)    ! mdbfova - fov@atovs -> scanpos@radiance
!        SATHDR(josat,MDBSABA) = ZENTSUP(jobs,7)    ! mdbsaba - bearing_azimuth@atovs -> azimuth@sat
!        SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,9)    ! mdbsoza - solar_zenith@atovs -> solar_zenith@sat
!        SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,10)   ! mdbsoba - solar_azimuth@atovs -> solar_azimuth@sat
!        SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,2)    ! mdbscla - scanline@atovs -> scanline@radiance
        ROBHDR(josat,MDB_AZIMUTH_AT_SAT)       = ZENTSUP(jobs,7)    ! azimuth@sat
        ROBHDR(josat,MDB_ZENITH_AT_SAT)        = ZENTSUP(jobs,6)    ! zenith@sat
        ROBHDR(josat,MDB_SOLAR_AZIMUTH_AT_SAT) = ZENTSUP(jobs,10)   ! solar_azimuth@sat
        ROBHDR(josat,MDB_SOLAR_ZENITH_AT_SAT)  = ZENTSUP(jobs,9)    ! solar_zenith@sat
        ROBHDR(josat,MDB_SCANPOS_AT_RADIANCE)  = ZENTSUP(jobs,3)    ! scanpos@radiance
        ROBHDR(josat,MDB_SCANLINE_AT_RADIANCE) = ZENTSUP(jobs,2)    ! scanline@radiance
      CASE (11)  ! airs
!        SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! mdbstha - station_height@atovs
!        SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,9)    ! mdbsaza - zenith@atovs
!        SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,11)   ! mdbfova - fov@atovs
!        SATHDR(josat,MDBSABA) = ZENTSUP(jobs,10)   ! mdbsaba - bearing_azimuth@atovs
!        SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,6)    ! mdbsoza - solar_zenith@atovs
!        SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,7)    ! mdbsoba - solar_azimuth@atovs
!        SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,3)    ! mdbscla - scanline@atovs
        ROBHDR(josat,MDB_AZIMUTH_AT_SAT)       = ZENTSUP(jobs,10)   ! azimuth@sat
        ROBHDR(josat,MDB_ZENITH_AT_SAT)        = ZENTSUP(jobs,9)    ! zenith@sat
        ROBHDR(josat,MDB_SOLAR_AZIMUTH_AT_SAT) = ZENTSUP(jobs,7)    ! solar_azimuth@sat
        ROBHDR(josat,MDB_SOLAR_ZENITH_AT_SAT)  = ZENTSUP(jobs,6)    ! solar_zenith@sat
        ROBHDR(josat,MDB_CLDCOVER_AT_RADIANCE) = ZENTSUP(jobs,1)    ! couche nuageuse
        ROBHDR(josat,MDB_SCANPOS_AT_RADIANCE)  = ZENTSUP(jobs,11)   ! scanpos@radiance
        ROBHDR(josat,MDB_SCANLINE_AT_RADIANCE) = ZENTSUP(jobs,3)    ! scanline@radiance
      CASE (16,27)  ! iasi & cris
        ROBHDR(josat,MDB_AZIMUTH_AT_SAT)       = ZENTSUP(jobs,10)   ! azimuth@sat
        ROBHDR(josat,MDB_ZENITH_AT_SAT)        = ZENTSUP(jobs,9)    ! zenith@sat
        ROBHDR(josat,MDB_SOLAR_AZIMUTH_AT_SAT) = ZENTSUP(jobs,7)    ! solar_azimuth@sat
        ROBHDR(josat,MDB_SOLAR_ZENITH_AT_SAT)  = ZENTSUP(jobs,6)    ! solar_zenith@sat
        ROBHDR(josat,MDB_CLDCOVER_AT_RADIANCE) = ZENTSUP(jobs,12)   ! couche nuageuse
        ROBHDR(josat,MDB_SCANPOS_AT_RADIANCE)  = ZENTSUP(jobs,11)   ! scanpos@radiance
        ROBHDR(josat,MDB_SCANLINE_AT_RADIANCE) = ZENTSUP(jobs,3)    ! scanline@radiance
      CASE (20,21,22,24,29,44,56)  ! seviri HR and CSR
!        SATHDR(josat,MDBSTHA) = ZENTSUP(jobs,5)    ! ncmstha - station_height@atovs
!        SATHDR(josat,MDBSAZA) = ZENTSUP(jobs,6)    ! ncmsaza - zenith@atovs
!        SATHDR(josat,MDBSOZA) = ZENTSUP(jobs,9)    ! ncmsoza - solar_zenith
        ROBHDR(josat,MDB_ZENITH_AT_SAT)       = ZENTSUP(jobs,6)    ! zenith@sat
        ROBHDR(josat,MDB_SOLAR_ZENITH_AT_SAT) = ZENTSUP(jobs,9)    ! solar_zenith@sat
        IF (INT(ZDATALOC(jobs,8)).EQ.29 .OR. INT(ZDATALOC(jobs,8)).EQ.44) THEN                      ! SEVIRI HR
!          SATHDR(josat,MDBFOVA) = ZENTSUP(jobs,3)    ! ncmfova - fov@atovs
!          SATHDR(josat,MDBSABA) = ZENTSUP(jobs,7)    ! ncmsaba - bearing_azimuth@atovs
!          SATHDR(josat,MDBSOBA) = ZENTSUP(jobs,10)   ! ncmsoba - solar_azimuth
!          SATHDR(josat,MDBSCLA) = ZENTSUP(jobs,2)    ! ncmscla - scanline@atovs
          ROBHDR(josat,MDB_AZIMUTH_AT_SAT)       = ZENTSUP(jobs,7)   ! azimuth@sat
          ROBHDR(josat,MDB_SOLAR_AZIMUTH_AT_SAT) = ZENTSUP(jobs,7)   ! solar_azimuth@sat
          ROBHDR(josat,MDB_CLDNE1_AT_RADIANCE)      = ZENTSUP(jobs,4)   ! cloud type - mdb* - cldne_1@atovs
          ROBHDR(josat,MDB_CLDNE2_AT_RADIANCE)      = ZENTSUP(jobs,8)   ! flag cloud type - mdb* - cldne_2@atovs
          ROBHDR(josat,MDB_CLDPTOP1_AT_RADIANCE)    = ZENTSUP(jobs,11)  ! press top cloud - mdb* - cldptop_1@atovs
          ROBHDR(josat,MDB_CLDPTOP2_AT_RADIANCE)    = ZENTSUP(jobs,12)  ! flag press top cloud - mdb* - cldptop_2@atovs

          ROBHDR(josat,MDB_SCANPOS_AT_RADIANCE)  = ZENTSUP(jobs,3)   ! scanpos@radiance
          ROBHDR(josat,MDB_SCANLINE_AT_RADIANCE) = ZENTSUP(jobs,2)   ! scanline@radiance
        ENDIF
      END SELECT
    ENDDO boucle_obs_ngthrb
    CALL putdb('BATOR_HDR',2,iret,info,0)
  ENDIF

! - III.3 - SCATT  (tables sat, scatt)
!.........................................................
  IF (KTNBDATA(kpool,NSCATT,1) > 0) THEN
    iret    = 0
    info(:) = 0
    CALL getdb('BATOR_HDR',3,iret,info,0,-1,-1,kpool,-1,-1,-1)
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr NSCATT : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat = 0
    inlv  = 0
    boucle_obs_scatt : DO j=1,pool_balance_nobs(kpool)
      jobs    = iobs_glob(j)
      icodmes = INT(ZDATALOC(jobs,2))
      iotp    = INT(ZENT(jobs,NCIOTP))
      IF (iotp /= NSCATT) CYCLE boucle_obs_scatt
      READ(CLSID(jobs),'(i8)') isat
      isensor = INT(ZDATALOC(jobs,8)) !CP required for map_mfids calling
      iprod    = INT(ZDATALOC(jobs,3))
      iprodsec = INT(ZDATALOC(jobs,9))
      josat    = josat + 1
      ROBHDR(josat,MLNK_SCATT2SCATT_BODY(1)) = inlv
      inlv                                   = inlv + ZDATALOC(jobs,1)
      ROBHDR(josat,MLNK_SCATT2SCATT_BODY(2)) = ZDATALOC(jobs,1)
      ROBHDR(josat,MDB_GEN_CENTRE_AT_SAT)    = iprod                    ! gen_centre@sat
      ROBHDR(josat,MDB_GEN_SUBCENTRE_AT_SAT) = iprodsec                 ! gen_subcentre@sat
      ROBHDR(josat,MDB_SATID_AT_SAT)         = isat                     ! satellite_identifier@sat
      IF (iprodsec > 0_jpim) THEN                                       ! datastream@sat
        ROBHDR(josat,MDB_DATASTREAM_AT_SAT)  = 1_jpim
      ELSE
        ROBHDR(josat,MDB_DATASTREAM_AT_SAT)  = 0_jpim
      ENDIF
      ROBHDR(josat,MDB_WVC_QF)    = ZENTSUP(jobs,2)  ! mdb_wvc_qf - wvc_qf@scat (flag productEUR ds bufr (Prescat|ESA|KNMI)
      ROBHDR(josat,MDBSCCNO)      = ZENTSUP(jobs,3)  ! mdbsccno - cellno@scatt
      ROBHDR(josat,MDBSCPFL)      = ZENTSUP(jobs,4)  ! mdbscpfl - prodflag@scatt (flag productION MAISON (RABSO|prebdm|screening))
      ROBHDR(josat,MDB_NRETR_AMB) = ZENTSUP(jobs,5)  ! mdb_nretr_amb - nretr_amb@scatt
      CALL map_mfids(igroupid, isat, iotp, icodmes, isensor, ireportype, isatinst) !CP required for isatinst
      ROBHDR(josat,MDB_SATINST_AT_SAT) = isatinst

    ENDDO boucle_obs_scatt
    CALL putdb('BATOR_HDR',3,iret,info,0)
  ENDIF

! - III.4 - SSMI   (tables sat, ssmi, radiance)
!.........................................................
  IF (KTNBDATA(kpool,NSATEM,4) > 0) THEN
    iret    = 0
    info(:) = 0
    CALL getdb('BATOR_HDR',4,iret,info,0,-1,-1,kpool,-1,-1,-1)
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr NSSMI : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat   = 0
    boucle_obs_ssmi : DO j=1,pool_balance_nobs(kpool)
      jobs    = iobs_glob(j)
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NSSMI) CYCLE boucle_obs_ssmi
      READ(CLSID(jobs),'(i8)') isat
      josat                                = josat + 1
      ROBHDR(josat,MLNK_SSMI2SSMI_BODY(1)) = inlv
      inlv                                 = inlv + ZDATALOC(jobs,1)
      ROBHDR(josat,MLNK_SSMI2SSMI_BODY(2)) = ZDATALOC(jobs,1)
      ROBHDR(josat,MDB_SATID_AT_SAT)       = isat
!x      SATHDR(josat,MDBORNO) = ZENTSUP(jobs,1)    ! mdborno - orbit@ssmi -> orbit@radiance
!x      SATHDR(josat,MDBSLNO) = ZENTSUP(jobs,2)    ! mdbslno - scanline@ssmi -> scanline@radiance
!x      SATHDR(josat,MDBPNAS) = ZENTSUP(jobs,3)    ! mdbpnas - scanpos@ssmi -> scanpos@radiance
!x      SATHDR(josat,MDBTOS)  = ZENTSUP(jobs,4)    ! mdbtos  - typesurf@ssmi -> typesurf@radiance
!x      SATHDR(josat,MDBVSG)  = ZENTSUP(jobs,5)    ! mdbvsg  - vertsign@ssmi
!x      SATHDR(josat,MDBZAN)  = ZENTSUP(jobs,6)    ! mdbzan  - zenith@ssmi -> zenith@sat
      ROBHDR(josat,MDB_ORBIT_AT_RADIANCE)     = ZENTSUP(jobs,1)    ! orbit@radiance
      ROBHDR(josat,MDB_SCANPOS_AT_RADIANCE)   = ZENTSUP(jobs,3)    ! scanpos@radiance
      ROBHDR(josat,MDB_SCANLINE_AT_RADIANCE)  = ZENTSUP(jobs,2)    ! scanline@radiance
      ROBHDR(josat,MDB_TYPESURF_AT_RADIANCE)  = ZENTSUP(jobs,4)    ! typesurf@radiance
      ROBHDR(josat,MDB_SATINST_AT_SAT) = isatinst

    ENDDO boucle_obs_ssmi
    CALL putdb('BATOR_HDR',4,iret,info,0)
  ENDIF

! - III.5 - RADAR
!.........................................................
  IF (KTNBDATA(kpool,NRADAR,1) > 0) THEN
    iret    = 0
    info(:) = 0
    CALL getdb('BATOR_HDR',5,iret,info,0,-1,-1,kpool,-1,-1,-1)
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr NRADAR : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat   = 0
    inlv    = 0
    boucle_obs_radar : DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      IF (iotp /= NRADAR) CYCLE boucle_obs_radar
      josat = josat + 1
      DO jb=1,JPXRADS
        if (Tref_radar(jb)%ident == nabso) then
          if (Tref_radar(jb)%type == CLSID(jobs)) then
            ident = 0
            do OdimConvert=0,4
              call mvbits(iachar(TREF_RADAR(jb)%type(4+OdimConvert:4+OdimConvert))-96,0,5,ident,5*Odimconvert)
            enddo
            ROBHDR(josat,MLNK_SAT2RADAR_STATION(1)) = jb-1
            CYCLE
          endif
        else
          READ(CLSID(jobs),'(i8)') ident
          if (Tref_radar(jb)%ident == ident) then
            ROBHDR(josat,MLNK_SAT2RADAR_STATION(1)) = jb-1
            CYCLE
          ENDIF
        endif
      ENDDO
      ROBHDR(josat,MLNK_SAT2RADAR_STATION(2))     = 1
      ROBHDR(josat,MLNK_RADAR2RADAR_BODY(1))      = inlv
      inlv                                        = inlv + ZDATALOC(jobs,1)
      ROBHDR(josat,MLNK_RADAR2RADAR_BODY(2))      = ZDATALOC(jobs,1)
      ROBHDR(josat,MDB_SATID_AT_SAT)              = ident
    ENDDO boucle_obs_radar
    CALL putdb('BATOR_HDR',5,iret,info,0)
  ENDIF

!*DP*  LIMB -> GNSSRO   modif bator_hdr_6.sql
! - III.6 - GNSSRO  (tables sat, gnssro)  obstype=NLIMB  codetype=NGPSRO
!.........................................................
  IF (KTNBDATA(kpool,NLIMB,2) > 0) THEN
    iret    = 0
    info(:) = 0
    CALL getdb('BATOR_HDR',6,iret,info,0,-1,-1,kpool,-1,-1,-1)
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr GNSSRO : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat   = 0
    inlv    = 0
    boucle_obs_gnssro : DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NGPSRO) CYCLE boucle_obs_gnssro
      josat = josat + 1
      READ(CLSID(jobs),'(i8)') isat
      ROBHDR(josat,MDB_SATID_AT_SAT) = isat
      ROBHDR(josat,MLNK_GNSSRO2GNSSRO_BODY(1))      = inlv
      inlv                                          = inlv + ZDATALOC(jobs,1)
      ROBHDR(josat,MLNK_GNSSRO2GNSSRO_BODY(2))      = ZDATALOC(jobs,1)
      ROBHDR(josat,MDB_RADCURV)       = ZENTSUP(jobs,1)        ! radius of curvature
      ROBHDR(josat,MDB_AZIMUTH_AT_SAT)= ZENTSUP(jobs,2)        ! satellite azimuth angle
!      ROBHDR(j,MDB_IDENT_AT_HDR) = INT(ZENTSUP(jobs,3))  ! sounding id,  ident@hdr disparu
      ROBHDR(josat,MDB_UNDULATION)    = ZENTSUP(jobs,5)        ! geoid undulation
      ROBHDR(josat,MDB_SATINST_AT_SAT) = isatinst

    ENDDO boucle_obs_gnssro
    CALL putdb('BATOR_HDR',6,iret,info,0)
  ENDIF

! - III.7 - AEOLUS  (tables sat, ,aeolus_auxmet, aeolus_l2c)  obstype=NLIDAR  codetype=NDWLPCD
!.........................................................
  IF (KTNBDATA(kpool,NLIDAR,1) > 0) THEN
    ! table sat
    iret    = 0
    info(:) = 0
<<<<<<< HEAD
    CALL getdb('BATOR_HDR',7,iret,info,0,zinfo,0,-1,-1,kpool,-1,-1,-1)
=======
    CALL getdb('BATOR_HDR',7,iret,info,0,-1,-1,kpool,-1,-1,-1)
>>>>>>> mf-CY46T1_bf.02
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'bator_hdr AEOLUS : ',UBOUND(ROBHDR,1),UBOUND(ROBHDR,2)
    josat   = 0
    boucle_obs_aeolus: DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
<<<<<<< HEAD
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NDWLPCD ) CYCLE boucle_obs_aeolus
      josat = josat + 1
      READ(CLSID(jobs),'(i8)') isat
      ROBHDR(josat,MDB_SATID_AT_SAT) = isat
      ROBHDR(josat,MDB_AZIMUTH_AT_SAT)= ZENTSUP(jobs,9)        ! satellite azimuth angle
    ENDDO boucle_obs_aeolus
    CALL putdb('BATOR_HDR',7,iret,info,0,zinfo,0)

    ! table aeolus_auxmet
    info(1) = inbosat
    info(2) = NUMPOOL
    CALL getatdb('@AEOLUS_AUXMET',-1,info,2)   ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table AEOLUS_AUXMET : ',info(1)
    josat   = 0
    boucle_auxmet_aeolus: DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NDWLPCD ) CYCLE boucle_auxmet_aeolus
      josat = josat + 1
=======
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NDWLPCD ) CYCLE boucle_obs_aeolus
      josat = josat + 1
      READ(CLSID(jobs),'(i8)') isat
      ROBHDR(josat,MDB_SATID_AT_SAT) = isat
      ROBHDR(josat,MDB_AZIMUTH_AT_SAT)= ZENTSUP(jobs,9)        ! satellite azimuth angle
    ENDDO boucle_obs_aeolus
    CALL putdb('BATOR_HDR',7,iret,info,0)

    ! table aeolus_auxmet
    info(1) = inbosat
    info(2) = NUMPOOL
    CALL getatdb('@AEOLUS_AUXMET',-1,info,2)   ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table AEOLUS_AUXMET : ',info(1)
    josat   = 0
    boucle_auxmet_aeolus: DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NDWLPCD ) CYCLE boucle_auxmet_aeolus
      josat = josat + 1
>>>>>>> mf-CY46T1_bf.02
      SATHDR(josat,:) = RABSO  
    ENDDO boucle_auxmet_aeolus
    CALL putatdb('@AEOLUS_AUXMET',-1,info,2)

    ! table aeolus_l2c
    info(1) = inbosat
    info(2) = NUMPOOL
    CALL getatdb('@AEOLUS_L2C',-1,info,2)   ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table AEOLUS_L2C : ',info(1)
    josat   = 0
    boucle_l2c_aeolus: DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes /= NDWLPCD ) CYCLE boucle_l2c_aeolus
      josat = josat + 1
      SATHDR(josat,:) = RABSO
    ENDDO boucle_l2c_aeolus
    CALL putatdb('@AEOLUS_L2C',-1,info,2)
<<<<<<< HEAD

=======
>>>>>>> mf-CY46T1_bf.02

  ENDIF


  DEALLOCATE(iobs_glob)

  IF (LHOOK) CALL DR_HOOK('BATOR_ECRLOCO',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_ecrloco

!======================================================================

SUBROUTINE bator_ecrbody(kpool)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  F. Guillaume 06/12/2010 : appel de bator_saisielnloc avec
!                            sous-centre producteur
!  F. Guillaume 18/12/2014 : appel de bator_saisielndiap avec
!                            format du message
! F. Duruisseau 26/09/2018 ! Q,T,RH error for BAYRAD
!-------------------------------------------------------------

#include "bator_fonction.func.h"

  INTEGER(KIND=JPIM), intent(IN)         :: kpool
  INTEGER(KIND=JPIM)                     :: jobs, iw0, iwagon, jw, icodmes, irdfl, ivcv, ivpa, ivref
  INTEGER(KIND=JPIM)                     :: ibnsv, ibnst, ibnvx, ibtro, ibsur, ibpar, iidnv
  INTEGER(KIND=JPIM)                     :: idsta, iotp, iprod, iprodsec, inlv, iflgz, iflg, iformat
  INTEGER(KIND=JPIM)                     :: iflgp, iniv, iovnm, j, jj, jw0
  INTEGER(KIND=JPIM)                     :: iovnm2,iwagon2,jw2 !*DP*
  INTEGER(KIND=JPIM),DIMENSION(JPMXVNM)  :: ilndiap
  INTEGER(KIND=JPIM),DIMENSION(NBLOCMAX) :: itlnloc
  INTEGER(KIND=JPIM)                     :: ilndiapw, ilnlocw
  INTEGER(KIND=JPIM),DIMENSION(3)        :: info
  INTEGER(KIND=JPIM),ALLOCATABLE         :: iobs_glob(:), iwag_glob(:)
  REAL(KIND=JPRD)                        :: zalt, zpres, zzdt, zzdz, zff, zdd, vppp, ZT4HU
  REAL(KIND=JPRD)                        :: ZHOOK_HANDLE
  REAL(KIND=JPRD)                        :: EWS,EWL
  REAL(KIND=JPRD)                        :: PTARG
  INTEGER(KIND=JPIM)                     :: ISEED,IMBRMAX
  TYPE(RANDOMNUMBERSTREAM)               :: YDSTREAM
  REAL(KIND=JPRB), ALLOCATABLE           :: ZRAND(:)

  EWS(PTARG) = EXP( 60.22274788372_JPRD -                                              &
 &             27.60156807553_JPRD*MAX(0._JPRD,SIGN(1._JPRD,273.16_JPRD-PTARG)) -         &
 &             ( 6822.400210096_JPRD -                                                 &
 &             526.9788711908_JPRD*MAX(0._JPRD,SIGN(1._JPRD,273.16_JPRD-PTARG)) )/PTARG - &
 &             LOG(PTARG)*( 5.139266694451_JPRD -                                     &
 &             4.576133536908_JPRD*MAX(0._JPRD,SIGN(1._JPRD,273.16_JPRD-PTARG)) )      )

  EWL(PTARG) = EXP( 60.22274788372_JPRD -                                              &
 &             6822.400210096_JPRD/PTARG - 5.139266694451_JPRD*LOG(PTARG) )

#include "openmp_obs.h"

  ALLOCATE(iobs_glob(pool_balance_nobs(kpool)))
  ALLOCATE(iwag_glob(pool_balance_nobs(kpool)))
  iobs_glob(:) = pool_balance_iobs_loc2global(kpool)
  iwag_glob(:) = pool_balance_iwag_loc2global_off(kpool)

!  initialisation table BODY
!===================================
  IF (LHOOK) CALL DR_HOOK('BATOR_ECRBODY',0,ZHOOK_HANDLE)
  info(1) = INBWAG                 ! nb de wagons
  info(2) = NUMPOOL
  CALL getatdb('@BODY',-1,info,2)  ! allocate ROBODY
  IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table BODY : ROBODY(',info(1),',',UBOUND(ROBODY,2),')'
!x  ROBODY(1:INBWAG,:) = 0
  ROBODY(1:INBWAG,MDBPRL)             = RABSO
  iwagon                              = 0

! Generation de nombres aleatoires de variance 1
  IF (LPERTOBS) THEN
    IMBRMAX=1000
    ISEED=(NUMPOOL-1)*IMBRMAX+NMEMBER
    CALL INITIALIZE_RANDOM_NUMBERS(ISEED,YDSTREAM)
    ALLOCATE(ZRAND(INBWAG))
    CALL GAUSSIAN_DISTRIBUTION(ZRAND,YDSTREAM)
  ENDIF

  boucle_obs_body : DO j=1,pool_balance_nobs(kpool)
    jobs     = iobs_glob(j)
    iw0      = iwag_glob(j)
    iotp     = INT(ZENT(jobs,NCIOTP))
    icodmes  = INT(ZDATALOC(jobs,2))
    iprod    = INT(ZDATALOC(jobs,3))
    iprodsec = INT(ZDATALOC(jobs,9))
    inlv     = INT(ZENT(jobs,NCINLV))
    iformat  = -1
    IF (ZENT(jobs,NCIRLN) /= RABSO .AND. iotp == NTEMP) THEN
      iformat = MOD(NINT(ZENT(jobs,NCIRLN)),1000)/100
    ENDIF


    CALL bator_saisielndiap(jobs,iotp,icodmes,iformat,ilndiap)
    CALL bator_saisielnloc(0,iotp,icodmes,CLSID(jobs),iprod,iprodsec,itlnloc)

!  - I.1 -  Saisie des parametres "simples" des wagons et
!           de la partie dependante du type de l'obs.
!========================================================

    boucle_wagon_body : DO jw=1,inlv   ! boucle sans decompte des vents
      iwagon = iwagon + 1
      iovnm = INT(ZWAGON(iw0+jw,NCIVNM))
! partie fixe du wagon
      ROBODY(iwagon,MDBVNM) = iovnm                 ! pk5int:varno@body
      SELECT CASE (iovnm)    ! pk5int:vertco_type@body /1,2,3,4/=/p,h,rad,scat/
    !VOIR : nvnumb, nscatt,... devrait etre parameter mais on ne va pas refaire le code
    !VOIR : sinon faire avec des elseif
      CASE (41,42,111,112,122,124,125)                ! scatt data
        SELECT CASE (iotp)
          CASE (9)
            ROBODY(iwagon,MDBVCO) = 4.0_JPRD
          CASE DEFAULT
            ROBODY(iwagon,MDBVCO) = 1.0_JPRD !VOIR val defaut mais plutot 2
        END SELECT
      CASE (110)
        ROBODY(iwagon,MDBVCO) = 2.0_JPRB   ! pressure
      CASE (119)
        ROBODY(iwagon,MDBVCO) = 3.0_JPRD   ! temp. brillance
      CASE (192)
        ROBODY(iwagon,MDBVCO) = 2.0_JPRD   ! ref. radar
      CASE (162)
        ROBODY(iwagon,MDBVCO) = 2.0_JPRD   ! gps-ro
      CASE (187)
        ROBODY(iwagon,MDBVCO) = 2.0_JPRD   ! doppler wind lidar (aeolus)
      CASE (195)
        ROBODY(iwagon,MDBVCO) = 2.0_JPRD   ! vrad. radar
      CASE DEFAULT
        ROBODY(iwagon,MDBVCO) = 1.0_JPRD ! pression
      END SELECT
      ROBODY(iwagon,MDBDEV1) = 0.0_JPRD               ! DATUM_EVENT1_t:event1@body
      ROBODY(iwagon,MDBDBLE) = 0.0_JPRD               ! DATUM_BLACKLIST_t:blacklist@body
      ROBODY(iwagon,MDBESQN) = iwagon               ! pk5int:entryno@body
      IF ((ZWAGON(iw0+jw,NCIPPP) == RABSO).OR.(iotp == NSCATT)) THEN
        ROBODY(iwagon,MDBPPP) = RABSO               ! pk9real:press@body
        ROBODY(iwagon,MDBPRL) = RABSO
        ROBODY(iwagon,MDBRBVC) = NABSO
      ELSE
        ROBODY(iwagon,MDBPPP) = ABS( ZWAGON(iw0+jw,NCIPPP) )  ! pk9real:press_rl@body
        ROBODY(iwagon,MDBPRL) = ROBODY(iwagon,MDBPPP)         ! pk9real:press@body
        IF (icodmes == NGTHRB) THEN
          SELECT CASE (INT(ZDATALOC(jobs,8)))  ! sensor
          CASE (11)
            ROBODY(iwagon,MDBPRL) = abs( ZWAGON(iw0+jw,NCIPRL) )
          CASE (20,21,22,24,56)
            ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
          END SELECT
        ENDIF
        ROBODY(iwagon,MDBRBVC) = 1.0_JPRD     ! canari standard
      ENDIF
! partie dependante de l'obs
      ROBODY(iwagon,MDBDEV2) = 0.0_JPRD

! - I.2 - Saisie des parametres "complexes" des wagons
!=========================================================

! - I.2.1 - codes qualite base de donnees (NCMRDFL)
!---------------------------------------------------------
      irdfl = 0
      IF ((iotp /= NSCATT).AND.(icodmes /= NPGPS).AND.(iotp /= NRADAR)) THEN
        IF (INT(ZDATALOC(jobs,8)) == 11 ) THEN  ! airs
          ivpa  = 0
          IF ( KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),1,9) /= 2 ) ivpa = 3    ! 1 pb sur 1 canal
          irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
        ELSE IF (ZWAGON(iw0+jw,NCIFLG) /= RABSO) THEN
          ivcv  = 0
          ivpa  = 0
          IF (KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),1,2) == 2) ivcv = 3 ! cq coor. verticale
          IF (KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),3,2) == 2) ivpa = 3 ! cq parametre mesure
          irdfl = KBITEC(irdfl,ivcv,4)      ! cq coor. verticale  bits 4 et 5
          irdfl = KBITEC(irdfl,ivpa,19)     ! cq para. mesure  bits 4 et 5 -> 19 et 20
        ENDIF
      ENDIF
      ROBODY(iwagon,MDBRDFL) = irdfl    ! DATUM_RDBFLAG_t:rdbflag@body

! - I.2.3 - conversion altitude en pression si necessaire
!---------------------------------------------------------
      IF ( (.NOT.ANY(icodmes == (/NPGPS,NDWLPCD/))).AND. &
        & (ZWAGON(iw0+jw,NCIFLG) /= RABSO) ) THEN
        iflgz = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),13,1)
        IF (iflgz == 1) THEN
          ROBODY(iwagon,MDBRBVC) = 2.0_JPRD
          IF (icodmes == NWPPCD)  ROBODY(iwagon,MDBPRL) = ROBODY(iwagon,MDBPRL)+ZENT(jobs,NCIALT)
          zalt = ROBODY(iwagon,MDBPRL)
          IF ( (iotp == NPILOT).AND. &
            & (.NOT.ANY(icodmes == (/NWPPCD,NEWPPCD/))) ) THEN
            zalt = zalt / RG
            ROBODY(iwagon,MDBPRL) = zalt
          ENDIF
          iniv = 1
          DO jj=1,9
            IF (zalt > RATMSZ(jj)) iniv=jj
          ENDDO
          zzdt = RDTDZ(iniv)
          zzdz = zalt - RATMSZ(iniv)
          IF (zzdt /= 0.0_JPRD) THEN
            zpres = RATMSP(iniv) * (1.+zzdt*zzdz/RATMST(iniv))**(-RG/RD/zzdt)
          ELSE
            zpres = RATMSP(iniv) * EXP(-RG/RD/RATMST(iniv)*zzdz)
          ENDIF
          IF ( iovnm /= VARNO%PS) ROBODY(iwagon,MDBPPP) = zpres
        ENDIF
      ENDIF

! - I.2.3 - codes liste noire (NCMFLG et NCMDSTA)
!---------------------------------------------------------
      idsta   = 0
<<<<<<< HEAD
 ! -- cas AEOLUS ou le status est préestimé dans bator_decodbufr
=======
      ! -- cas AEOLUS ou le status est préestimé dans bator_decodbufr
>>>>>>> mf-CY46T1_bf.02
      if (iovnm == VARNO%LOS) idsta = ZWAGON(iw0+jw,6)  ! 6 datum_status
      iflg = 0
      idsta = KBITEC(idsta,IPACTIF(iovnm),1)
      idsta = KBITEC(idsta,IPPASSIF(iovnm),2)
      ilnlocw = -999
      ilndiapw = ilndiap(iovnm)
      IF(ilndiap(iovnm) > 0) CALL bator_saisielndiapw(ilndiap(iovnm),iwagon,ilndiapw)
      IF (iotp /= NSATEM) THEN
        ivref = iovnm
      ELSE
        ivref = INT(ZDATALOC(jobs,8))
      ENDIF
      vppp = ROBODY(iwagon,MDBPPP)
      IF (iovnm == 162) vppp = ZWAGON(iw0+jw,NCIPRL) ! use press_rl for gps-ro
      IF (INT(ROBODY(iwagon,MDBVCO)) == 1) vppp = vppp/100.
      IF (SUM(IABS(itlnloc(:))) /= 0) CALL bator_saisielnlocw(itlnloc,ivref,jobs,vppp,ilnlocw)
      IF ((ilndiapw < 0).OR.(ilnlocw == 0)) THEN
        idsta = KBITEC(idsta,1,4)
        iflg = KBITEC(iflg,1,20)
      ENDIF
      IF ((iotp == NSATEM).AND.(INT(ZDATALOC(jobs,8)) == 11)) THEN  ! airs
        IF (INT(ROBODY(iwagon,MDBRDFL)) /= 0) idsta = KBITEC(idsta,1,4)
      ENDIF
      IF ((icodmes == NPGPS).AND.(INT(ZDATALOC(jobs,5)) == 1)) idsta = KBITEC(idsta,1,4) ! gps sol
      ROBODY(iwagon,MDBFLG) = iflg       ! DATUM_FLAG_t:anflag@body
      ROBODY(iwagon,MDBDSTA) = idsta     ! STATUS_t:status@body

! - I.2.4 - Saisie des valeurs observees ou mesurees
!     mise a jour NCMESQN
!=========================================================

! - 4.1 - Saisies des vents
!---------------------------------------------------------------

! - 4.1.a - Saisie d'un vent (conversion de DD et FF en u et v)
!---------------------------------------------------------------
      IF ((iovnm == VARNO%U).OR.(iovnm == VARNO%U10M.AND.iotp /= NSCATT)) THEN
        iwagon = iwagon + 1    ! dedoublement du wagon
!*AF is it in conv_body???        ROBODY(iwagon,MDBVCO:MDBTELID)  = ROBODY(iwagon-1,MDBVCO:MDBTELID)
!*DP*  dedoublement du wagon   sans VARBC ??? a vérifier
        ROBODY(iwagon,MDBVCO:MDBDEV2)  = ROBODY(iwagon-1,MDBVCO:MDBDEV2)
        ROBODY(iwagon,MDBESQN) = iwagon
        ROBODY(iwagon-1,MDBVAR) = -ZWAGON(iw0+jw,NCIPRL) *     &! real8:obsvalue@body
         & SIN(ZWAGON(iw0+jw,NCIVAR)*RADIANS)
        ROBODY(iwagon,MDBVAR) = -ZWAGON(iw0+jw,NCIPRL) * &
         & COS(ZWAGON(iw0+jw,NCIVAR)*RADIANS)
!*DP*  supprimé (windaux)    ROBODY(iwagon-1,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,NCIPRL)  ! ff
!*DP*  supprimé        ROBODY(iwagon,MDB_AUX_AT_BODY(1))   = ZWAGON(iw0+jw,NCIVAR)  ! dd
        ROBODY(iwagon,MDBVNM) = INT(ZWAGON(iw0+jw,NCIVNM))+1        ! 1 -> 2, 56 -> 57
        IF (ZWAGON(iw0+jw,NCIFLG) /= RABSO) THEN         ! adaptation NCMRBVC
          iflgp = 0
          iflgz = 0
          iflgp = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),12,1)  ! Pascals
          iflgz = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),13,1)  ! Metres
          IF (iflgp == 1) THEN
            ROBODY(iwagon-1:iwagon,MDBRBVC) = 1
          ELSEIF (iflgz == 1) THEN
            ROBODY(iwagon-1:iwagon,MDBRBVC) = 2
          ENDIF
        ENDIF

! - 4.1.b - Saisie des composantes u et v des PROFILER
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%V) THEN
        iwagon = iwagon + 1    ! dedoublement du wagon
        ROBODY(iwagon-1,MDBVNM) = VARNO%U    ! wagon 1
        ROBODY(iwagon-1,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBVNM) = VARNO%V      ! wagon 2
        ROBODY(iwagon,MDBVCO)  = ROBODY(iwagon-1,MDBVCO)
        ROBODY(iwagon,MDBRDFL) = ROBODY(iwagon-1,MDBRDFL)
        ROBODY(iwagon,MDBFLG)  = ROBODY(iwagon-1,MDBFLG)
        ROBODY(iwagon,MDBDSTA) = ROBODY(iwagon-1,MDBDSTA)
        ROBODY(iwagon,MDBDEV1) = ROBODY(iwagon-1,MDBDEV1)
        ROBODY(iwagon,MDBDBLE) = ROBODY(iwagon-1,MDBDBLE)
        ROBODY(iwagon,MDBESQN) = iwagon
        ROBODY(iwagon,MDBPPP)  = ROBODY(iwagon-1,MDBPPP)
        ROBODY(iwagon,MDBPRL)  = ROBODY(iwagon-1,MDBPRL)
        ROBODY(iwagon,MDBVAR)  = ZWAGON(iw0+jw,NCIPRL)
!*DP* inutile   CALL ddff(ROBODY(iwagon-1,MDBVAR),ROBODY(iwagon,MDBVAR),zdd,zff)
!*AF moved to conv_body        ROBODY(iwagon,MDBTELID) = ROBODY(iwagon-1,MDBTELID)  ! LEVEL_t:level@body   MDBTELID=MDBPILID
!*DP*        ROBODY(iwagon,MDB_LEVEL_AT_CONV_BODY) = ROBODY(iwagon-1,MDB_LEVEL_AT_CONV_BODY)  ! LEVEL_t:level@body   MDBTELID=MDBPILID
        ROBODY(iwagon,MDBRBVC) = ROBODY(iwagon-1,MDBRBVC)

! - 4.1.c - Saisie des vents scatt et calcul ddff
!--------------------------------------------------------
      ELSEIF ((iovnm == VARNO%SCATU).OR.(iovnm == VARNO%SCATV).OR. &
         & (iovnm == VARNO%DD).OR.(iovnm == VARNO%FF)    .OR. &
         & (iovnm == VARNO%U10M).OR.(iovnm == VARNO%V10M)) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,NCIPPP) ! MDBSCRES - invresid@scatt_body
        ZDATAWAG(iwagon,4)  = ZWAGON(iw0+jw,3)      ! MDB_LIKELIHOOD_AT_SCATT_BODY - likelihood@scatt_body
        IF (iovnm == VARNO%SCATV.OR.ROBODY(iwagon,MDBVNM) == VARNO%V10M) THEN
!*DP*  inutile  IF (ROBODY(iwagon-1,MDBVAR)/=RABSO.AND.ROBODY(iwagon,MDBVAR)/=RABSO) &
!*DP*            & CALL DDFF(ROBODY(iwagon-1,MDBVAR),ROBODY(iwagon,MDBVAR),zdd,zff)
!*DP*  supprime          ROBODY(iwagon-1,MDB_AUX_AT_BODY(1)) = zff
!*DP*        ROBODY(iwagon  ,MDB_AUX_AT_BODY(1)) = zdd
        ENDIF

! - 4.1.d - Saisie des sigma0s scatt !ERS/ASCAT only
!--------------------------------------------------------
      ELSEIF (iovnm == VARNO%SCATSS) THEN
        ROBODY(iwagon,MDBVAR)   = ZWAGON(iw0+jw,NCIVAR) ! backscatter value (dB) (in LMKCMARPL(IFS) db-->watt)
        ZDATAWAG(iwagon,5) = ZWAGON(iw0+jw, 6)  ! MDB_MPC_AT_SCATT_BODY - mpc
        ZDATAWAG(iwagon,6) = ZWAGON(iw0+jw, 7)  ! MDBSCBAA - azimuth (deg) (in LMKCMARPL(IFS) deg-->rad)
        ZDATAWAG(iwagon,7) = ZWAGON(iw0+jw, 8)  ! MDBSCBIA - incidence (deg) (idem ci-dessus)
        ZDATAWAG(iwagon,8) = ZWAGON(iw0+jw, 9)  ! MDBSCKP  - Kp noise value (%)
        ZDATAWAG(iwagon,9) = ZWAGON(iw0+jw, 10) ! MDBSCKPQ - kp_qf
        ZDATAWAG(iwagon,10) = ZWAGON(iw0+jw,11) ! MDBSCS0Q - sigma0_qf
        ZDATAWAG(iwagon,11) = ZWAGON(iw0+jw,12) ! MDBSCLFR - land_fraction

! - 4.1.e - Saisie des parties Normalized Soil Moisture / Soil Moisture !ASCAT only
!---------------------------------------------------------
      ELSEIF (iovnm == VARNO%NSOILM.OR.iovnm == VARNO%SOILM) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) ! soil moisture
        ZDATAWAG(iwagon,12)   = ZWAGON(iw0+jw,13)     ! MDBSCSMS - soilmoist_sd@scatt_body
        ZDATAWAG(iwagon,13)   = ZWAGON(iw0+jw,14)     ! MDBSCSMC - soilmoist_cf@scatt_body
        ZDATAWAG(iwagon,14)   = ZWAGON(iw0+jw,15)     ! MDBSCSMP - soilmoist_pf@scatt_body
        ZDATAWAG(iwagon,15)   = ZWAGON(iw0+jw,16)     ! MDBSCSMW - wetland_fraction@scatt_body
        ZDATAWAG(iwagon,16)   = ZWAGON(iw0+jw,17)     ! MDBSCSMT - topo_complex@scatt_body

! - 4.1.f - Saisie horizontal line-of-sight wind component !doppler wind lidar (aeolus)
!--------------------------------------------------------------------------------------
      ELSEIF (iovnm == VARNO%LOS) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)  ! 4 obsvalue
        ROBODY(iwagon,MDBDEV1)= ZWAGON(iw0+jw,NCIFLG)  ! 5 datum_event1
        ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,7)          ! 7 obs_error

! - 4.2 - Saisie d'une humidite (passage de pourcents a l'intervalle 0,1)
!----------------------------------------------------
      ELSEIF ((iovnm == VARNO%RH).OR.(iovnm == VARNO%RH2M).OR.  &
        & (iovnm == VARNO%RHLAY)) THEN

        IF ((iotp == NSYNOP).AND.(iovnm == VARNO%RH2M)) THEN
          iwagon2 = iwagon-jw-1
          ZT4HU=-999.
          boucle_wagon_body2 : DO jw2=1,inlv   ! on cherche la temperature
            iwagon2 = iwagon2 + 1
            iovnm2 = INT(ZWAGON(iw0+jw2,NCIVNM))
            IF (iovnm2 == VARNO%T2M) ZT4HU=ZWAGON(iw0+jw2,NCIVAR)
          ENDDO boucle_wagon_body2
          IF ((ZT4HU > 0.).AND.(ZT4HU < 400.)) THEN
            ZWAGON(iw0+jw,NCIVAR) = ZWAGON(iw0+jw,NCIVAR)*EWL(ZT4HU)/EWS(ZT4HU)
          ENDIF
        ENDIF

        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) * 0.01_JPRD
        IF ((iovnm == VARNO%RH).AND.(iotp == NRADAR)) THEN
          ROBODY(iwagon,MDBPRL) = RABSO
          ROBODY(iwagon,MDBPPP) = ZWAGON(iw0+jw,NCIPRL)
!*DP*  voir avec EW l'utilisation   création colonne dans radar_body ?
!*AF a new column to be defined???          ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,6) ! attenuation du pixel
!*AF a new column to be defined???               ROBODY(iwagon,MDB_AUX_AT_BODY(2)) = ZWAGON(iw0+jw,7) ! flag statique echos fixes
          ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,8) ! flgdyn
          ZDATAWAG(iwagon,4) = ZWAGON(iw0+jw,9) ! distance
          ZDATAWAG(iwagon,5) = ZWAGON(iw0+jw,2) ! elevation
          ZDATAWAG(iwagon,6) = ZWAGON(iw0+jw,10) ! polarisation
          ZDATAWAG(iwagon,7) = ZWAGON(iw0+jw,11) ! anaprop
          ZDATAWAG(iwagon,8) = ZWAGON(iw0+jw,12) ! time
          ZDATAWAG(iwagon,9) = ZWAGON(iw0+jw,5)  ! Azimuth
        ENDIF

! - 4.3 - Saisie d'une humidite specifique
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%Q) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,NCIPRL)

! - 4.4 - Saisie de temperature de brillance
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%RAWBT) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
!x      ROBODY(iwagon,MDBRBVC) = 3

! - 4.5 - Saisie de temperature virtuelle (conversion en epaisseur)
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%VT) THEN
        ROBODY(iwagon,MDBVNM) = VARNO%DZ
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        ROBODY(iwagon,MDBVAR) = RCOEF * ZWAGON(iw0+jw,NCIVAR) * &
          & LOG10(ROBODY(iwagon,MDBPRL)/ROBODY(iwagon,MDBPPP)) * RG

! - 4.6 - Saisie des precipitations (passage de mm en kg/m2/s)
!  (duree stockee dans NCMPRL)
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%RR) THEN
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) / ROBODY(iwagon,MDBPRL)

! - 4.7 - Saisie de la neige (passage de  m en kg.m-2 avec d = 100 kg.m-3)
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%SFALL) THEN
        IF (ZWAGON(iw0+jw,NCIPRL) /= RABSO)  &
          & ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) * 100._JPRD

! - 4.8 - Saisie VAR + PRL
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%DZ) THEN  ! epaisseur de couche (pour les SATEM)
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
      ELSEIF (iovnm == VARNO%PWC) THEN  ! contenus en eau precipitable
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)

! - 4.9 - Saisie radar
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%REFL .OR. iovnm == VARNO%DOPP) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        ROBODY(iwagon,MDBPPP) = RABSO
!*DP*  voir avec EW l'utilisation   création colonne dans radar_body ?
!*AF a new column to be defined???             ROBODY(iwagon,MDB_AUX_AT_BODY(1)) = ZWAGON(iw0+jw,6) ! attenuation du pixel
!*AF a new column to be defined???             ROBODY(iwagon,MDB_AUX_AT_BODY(2)) = ZWAGON(iw0+jw,7) ! flag statique echos fixes
        ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,8) ! flgdyn
        ZDATAWAG(iwagon,4) = ZWAGON(iw0+jw,9) ! distance
        ZDATAWAG(iwagon,5) = ZWAGON(iw0+jw,2) ! elevation
        ZDATAWAG(iwagon,6) = ZWAGON(iw0+jw,10) ! polarisation
        ZDATAWAG(iwagon,7) = ZWAGON(iw0+jw,11) ! anaprop
        ZDATAWAG(iwagon,8) = ZWAGON(iw0+jw,12) ! time
        ZDATAWAG(iwagon,9) = ZWAGON(iw0+jw,5)  ! Azimuth

! - 4.10 - Saisie VAR
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%Z) THEN    ! geopotentiel
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ELSEIF ((iovnm == VARNO%T).OR.(iovnm == VARNO%TD).OR.   &! temperature
        & (iovnm == VARNO%T2M).OR.(iovnm == VARNO%TD2M).OR.    &
        & (iovnm == VARNO%TS)) THEN
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ELSEIF (iovnm == VARNO%N) THEN  ! nebulosites
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
      ELSEIF (iovnm == VARNO%O3LAY) THEN  ! ozone
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)

! - 4.11 - ground-based GPS
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%APDSS) THEN ! ground-based GPS
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) ! ZTD observation
        ROBODY(iwagon,MDBASO) = ZWAGON(iw0+jw,NCIPPP) ! integration time
        IF (ZWAGON(iw0+jw,NCIPRL) .GE. 1.E-6_JPRD .AND. &
          & ZWAGON(iw0+jw,NCIPRL) .LE. 1._JPRD) THEN
          ZDATAWAG(iwagon,3) = ZWAGON(iw0+jw,NCIPRL)    ! save ZTD error for l8r
        ELSE
          ZDATAWAG(iwagon,3) = 0.010_JPRD               ! set ZTD error to 10mm
        ENDIF
        IF (ZDATALOC(jobs,5) == 0) ROBODY(iwagon,MDBTORB) = ZWAGON(iw0+jw,NCIFLG)/1000000.

! - 4.12 - gps radio occultation
!----------------------------------------------------
      ELSEIF (iovnm == VARNO%BEND_ANGLE) THEN ! gpsro
        ROBODY(iwagon,MDBPPP) = ZWAGON(iw0+jw,NCIPPP) !2 impact parameter
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL) !3 height above geoid
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR) !4 observation (bending angle)

! - 4.12b - Pmer/Ps (land synop & radomeh) only used in fcqodb
!---------------------------------------------------------
      ELSEIF (iovnm == VARNO%PMSL) THEN ! Pmer
        ROBODY(iwagon,MDBPPP) = ZWAGON(iw0+jw,NCIPPP)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)

      ELSEIF (iovnm == VARNO%PS) THEN ! Ps
        ROBODY(iwagon,MDBPPP) = ZWAGON(iw0+jw,NCIPPP)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)

! - 4.12c - Hmr (humidity mixing ratio) only used for amdaromm
!-------------------------------------------------------------
      ELSEIF (iovnm == VARNO%humidity_mixing_ratio) THEN ! Hmr
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)

! - 4.12c - Hmr (humidity mixing ratio) only used for amdaromm
!-------------------------------------------------------------
      ELSEIF (iovnm == VARNO%humidity_mixing_ratio) THEN ! Hmr
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)

! - 4.13 - Autre parametre
!----------------------------------------------------
      ELSE
        ROBODY(iwagon,MDBVAR) = ZWAGON(iw0+jw,NCIVAR)
        ROBODY(iwagon,MDBPRL) = ZWAGON(iw0+jw,NCIPRL)
        WRITE (BATOUT,401) INT(ZENT(jobs,NCIOTP)),jobs,iovnm
      ENDIF

!     Perturbation Hu2m (7), T2m (10), SST (12) pour les SYNOP et les DRIBU
      IF (LPERTOBS) THEN
        IF ( (iotp == NSYNOP .OR.  iotp == NDRIBU) &
      & .AND.(iovnm == VARNO%RH2M .OR. iovnm == VARNO%T2M &
      &  .OR. iovnm == VARNO%TS) ) THEN
          ROBODY(iwagon,MDBVAR) = ROBODY(iwagon,MDBVAR) + &
      &                           ECTERO(iotp,1,iovnm,1)*ZRAND(iwagon)
        ENDIF
      ENDIF

    ENDDO boucle_wagon_body

  ENDDO boucle_obs_body

  DO jw = 1,INBWAG ! ex table "update"
    ROBODY(jw,MDBOMN) = RABSO
    ROBODY(jw,MDBOMF) = RABSO
!x    ROBODY(jw,MDBFGC1) = RABSO
!x    ROBODY(jw,MDBFGC2) = RABSO
    ROBODY(jw,MDB_QC_A)   = RABSO
    ROBODY(jw,MDB_QC_L)   = RABSO
    ROBODY(jw,MDB_QC_PGE) = RABSO
    ZDATAWAG(jw,1)        = ROBODY(jw,MDBVNM)
    ZDATAWAG(jw,2)        = ROBODY(jw,MDBPPP) ! pour paob, satob, temp, pilot - initialisation MDBOER
  ENDDO

  CALL putatdb('@BODY',-1,info,2)

! Desallocation de ZRAND
  IF (LPERTOBS) THEN
    DEALLOCATE(ZRAND)
  ENDIF

! table CONV_BODY
!================================
  inlv = 0
  DO j=1,pool_balance_nobs(kpool)
    jobs = iobs_glob(j)
    iotp = INT(ZENT(jobs,NCIOTP))
    if ( ANY(iotp==(/NSYNOP,NAIREP,NDRIBU,NTEMP,NPILOT,NPAOB/)) ) inlv = inlv + INT(ZDATALOC(jobs,1))
  ENDDO
  IF (inlv > 0) THEN
    info(1) = inlv
    info(2) = NUMPOOL
    CALL getatdb('@CONV_BODY',-1,info,2)  ! allocate SATBODY
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table CONV_BODY : SATBODY(',info(1),',',UBOUND(SATBODY,2),')'
    iwagon = 0
    boucle_conv_body : DO j=1,pool_balance_nobs(kpool)
      jobs     = iobs_glob(j)
      iw0      = iwag_glob(j)
      iotp     = INT(ZENT(jobs,NCIOTP))
      icodmes  = INT(ZDATALOC(jobs,2))
      if ( ANY(iotp==(/NSYNOP,NAIREP,NDRIBU,NTEMP,NPILOT,NPAOB/)) ) then
        inlv     = INT(ZENT(jobs,NCINLV))
        boucle_wagon_conv_body : DO jw=1,inlv   ! boucle sans decompte des vents
          iwagon = iwagon + 1
          iovnm = INT(ZWAGON(iw0+jw,NCIVNM))
          IF ( (iotp == NSYNOP).OR.(iotp == NDRIBU) ) THEN
            SATBODY(iwagon,MDB_PPCODE_AT_CONV_BODY) = INT(ZENT(jobs,NCISTD))/100000 ! pk9int:ppcode@body
          ENDIF
          IF ( ANY(iotp == (/NAIREP,NPAOB/)) ) SATBODY(iwagon,MDB_PPCODE_AT_CONV_BODY) = RABSO  ! pk9int:ppcode@body
          IF ( (iotp == NTEMP).OR.(iotp == NPILOT .AND. icodmes /= NDWLPCD) ) THEN
            ibnsv = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)), 5,1) ! niveau significatif de vent
            ibnst = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)), 6,1) ! niveau significatif de temperature
            ibnvx = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)), 7,1) ! niveau de vent maximal
            ibtro = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)), 8,1) ! niveau tropopause
            ibsur = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),10,1) ! niveau de surface
            ibpar = KBITLU(INT(ZWAGON(iw0+jw,NCIFLG)),14,2) ! 0=A, 1=B, 2=C, 3=D
            iidnv = 0
            iidnv = KBITEC(iidnv,ibnvx,1)     ! NPMWLBP
            iidnv = KBITEC(iidnv,ibtro,2)     ! NPTROBP
            iidnv = KBITEC(iidnv,1,6-ibpar)   ! NPxPABD  x=A,B,C,D
            iidnv = KBITEC(iidnv,ibsur,7)     ! NPSURBP
            iidnv = KBITEC(iidnv,ibnsv,8)     ! NPSWLBP
            iidnv = KBITEC(iidnv,ibnst,9)     ! NPSTLBP
            SATBODY(iwagon,MDB_LEVEL_AT_CONV_BODY) = iidnv   ! LEVEL_t:level@body   MDBTELID=MDBPILID
          ENDIF
!*DP*          IF ((iovnm == VARNO%U).OR.(iovnm == VARNO%U10M.AND.iotp /= NSCATT)) THEN
          IF ((iovnm == VARNO%U).OR.(iovnm == VARNO%U10M)) THEN
            iwagon = iwagon + 1    ! dedoublement du wagon
            SATBODY(iwagon,MDB_PPCODE_AT_CONV_BODY) = SATBODY(iwagon-1,MDB_PPCODE_AT_CONV_BODY)
            SATBODY(iwagon,MDB_LEVEL_AT_CONV_BODY) = SATBODY(iwagon-1,MDB_LEVEL_AT_CONV_BODY)
          ELSEIF (iovnm == VARNO%V) THEN  ! Saisie des composantes u et v des PROFILER
            iwagon = iwagon + 1    ! dedoublement du wagon
            SATBODY(iwagon,MDB_LEVEL_AT_CONV_BODY) = SATBODY(iwagon-1,MDB_LEVEL_AT_CONV_BODY)
          ENDIF
        ENDDO boucle_wagon_conv_body
      ENDIF
    ENDDO boucle_conv_body
    CALL putatdb('@CONV_BODY',-1,info,2)
  ENDIF

! table SCATT_BODY
!================================
  inlv = 0
  DO j=1,pool_balance_nobs(kpool)
    jobs = iobs_glob(j)
    iotp = INT(ZENT(jobs,NCIOTP))
    IF (iotp == NSCATT) inlv = inlv + INT(ZDATALOC(jobs,1))
  ENDDO
  IF (inlv > 0) THEN
    info(1) = inlv
    info(2) = NUMPOOL
    info(3) = NSCATT
    CALL getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table SCATT_BODY : SATBODY(',info(1),',',UBOUND(SATBODY,2),')'
    iwagon = 0
    jw0    = 0
!    SATBODY(:,:) = 0
    boucle_body_scatt : DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      inlv = INT(ZDATALOC(jobs,1))
      IF (iotp == NSCATT) THEN
        DO jw=1,inlv
          iwagon = iwagon+1
!x  if ((ZDATAWAG(jw0+jw,1) == VARNO%SCATV).or.(ZDATAWAG(jw0+jw,1) == VARNO%SCATU)) then
          SATBODY(iwagon,MDBSCRES)  = ZDATAWAG(jw0+jw,3)   ! invresid@scatt_body
          SATBODY(iwagon,MDB_LIKELIHOOD_AT_SCATT_BODY) = ZDATAWAG(jw0+jw,4) ! likelihood@scatt_body
!x        elseif (ZDATAWAG(jw0+jw,1) == VARNO%SCATSS) then
          SATBODY(iwagon,MDB_MPC_AT_SCATT_BODY) = ZDATAWAG(jw0+jw,5)  ! mpc@scatt_body
          SATBODY(iwagon,MDBSCBAA)  = ZDATAWAG(jw0+jw,6)   ! azimuth@scatt_body
          SATBODY(iwagon,MDBSCBIA)  = ZDATAWAG(jw0+jw,7)   ! incidence@scatt_body
          SATBODY(iwagon,MDBSCKP)   = ZDATAWAG(jw0+jw,8)   ! kp@scatt_body
          SATBODY(iwagon,MDBSCKPQ)  = ZDATAWAG(jw0+jw,9)   ! kp_qf@scatt_body
          SATBODY(iwagon,MDBSCS0Q)  = ZDATAWAG(jw0+jw,10)   ! sigma0_qf@scatt_body
          SATBODY(iwagon,MDBSCLFR)  = ZDATAWAG(jw0+jw,11)  ! land_fraction@scatt_body
!x        elseif (ZDATAWAG(jw0+jw,1) == VARNO%NSOILM) then
          SATBODY(iwagon,MDBSCSMS)  = ZDATAWAG(jw0+jw,12)  ! soilmoist_sd@scatt_body
          SATBODY(iwagon,MDBSCSMC)  = ZDATAWAG(jw0+jw,13)  ! soilmoist_cf@scatt_body
          SATBODY(iwagon,MDBSCSMP)  = ZDATAWAG(jw0+jw,14)  ! soilmoist_pf@scatt_body
          SATBODY(iwagon,MDBSCSMW)  = ZDATAWAG(jw0+jw,15)  ! wetland_fraction@scatt_body
          SATBODY(iwagon,MDBSCSMT)  = ZDATAWAG(jw0+jw,16)  ! topo_complex@scatt_body
!x        endif
        ENDDO
      ENDIF
      jw0 = jw0+inlv
    ENDDO boucle_body_scatt
    CALL putatdb('@SATBODY',-1,info,3)
  ENDIF

! tables RADAR_BODY
!================================
  inlv = 0
  DO j=1,pool_balance_nobs(kpool)
    jobs = iobs_glob(j)
    iotp = INT(ZENT(jobs,NCIOTP))
    IF (iotp == NRADAR) inlv = inlv + INT(ZDATALOC(jobs,1))
  ENDDO
  IF (inlv > 0) THEN
    info(1) = inlv
    info(2) = NUMPOOL
    info(3) = 1*100 + NRADAR
    CALL getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table RADAR_BODY : SATBODY(',&
                                           & UBOUND(SATBODY,1)-1,',',UBOUND(SATBODY,2),')'
    iwagon = 0
    jw0    = 0
!    SATBODY(:,:)=0
    boucle_body_radar : DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iotp = INT(ZENT(jobs,NCIOTP))
      inlv=INT(ZDATALOC(jobs,1))
      IF (iotp == NRADAR) THEN
        DO jw=1,inlv
          iwagon = iwagon+1
          SATBODY(iwagon,MDB_FLGDYN_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,3)
          SATBODY(iwagon,MDB_DISTANCE_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,4)
          SATBODY(iwagon,MDB_ELEVATION_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,5)
          SATBODY(iwagon,MDB_POLARISATION_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,6)
          SATBODY(iwagon,MDB_ANAPROP_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,7)
          SATBODY(iwagon,MDB_TIME_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,8)
          SATBODY(iwagon,MDB_AZIMUTH_AT_RADAR_BODY) = ZDATAWAG(jw0+jw,9)
        ENDDO
      ENDIF
      jw0 = jw0+inlv
    ENDDO boucle_body_radar
    CALL putatdb('@SATBODY',-1,info,3)
  ENDIF

! LFM ! table RADIANCE_BODY
!================================
  inlv = 0
  DO j=1,pool_balance_nobs(kpool)
    jobs = iobs_glob(j)
    icodmes  = INT(ZDATALOC(jobs,2))
    ! IF (ANY(icodmes==(/NGTHRB,NSSMI/))) inlv = inlv + INT(ZDATALOC(jobs,1))
    IF (ANY(icodmes==(/NGTHRB/))) inlv = inlv + INT(ZDATALOC(jobs,1))
  ENDDO
  IF (inlv > 0) THEN
    info(1) = inlv
    info(2) = NUMPOOL
    CALL getatdb('@RADIANCE_BODY',-1,info,2)  ! allocate SATBODY
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table RADIANCE_BODY : SATBODY(',info(1),',',UBOUND(SATBODY,2),')'
    iwagon = 0
    ! SATBODY(:,:) = 0 
    boucle_body_radiance : DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iw0 = iwag_glob(j)
      icodmes  = INT(ZDATALOC(jobs,2))
      inlv = INT(ZDATALOC(jobs,1))
      IF (icodmes == NGTHRB) THEN
        DO jw=1,inlv
          iwagon = iwagon+1
          SATBODY(iwagon,MDB_STDEV_AVERAGED)        = ZWAGON(iw0+jw,6) !6 Obs std dev
          SATBODY(iwagon,MDB_NOBS_AVERAGED)         = ZWAGON(iw0+jw,7) !7 Navg obs
        ENDDO
      ENDIF
    ENDDO boucle_body_radiance
    CALL putatdb('@RADIANCE_BODY',-1,info,2)
  ENDIF

!*DP*   table vide ?
! table GNSSRO_BODY
!================================
  inlv = 0
  DO j=1,pool_balance_nobs(kpool)
    jobs = iobs_glob(j)
    icodmes  = INT(ZDATALOC(jobs,2))
    IF (icodmes == NGPSRO) inlv = inlv + INT(ZDATALOC(jobs,1))
  ENDDO
  IF (inlv > 0) THEN
    info(1) = inlv
    info(2) = NUMPOOL
    info(3) = NGPSRO*100 + NLIMB
    CALL getatdb('@SATBODY',-1,info,3)  ! allocate SATBODY
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table GNSSRO_BODY : SATBODY(',info(1),',',UBOUND(SATBODY,2),')'
    iwagon = 0
!??    SATBODY(:,:) = 0
    boucle_body_gnssro : DO j=1,pool_balance_nobs(kpool)
      jobs = iobs_glob(j)
      iw0 = iwag_glob(j)
      icodmes  = INT(ZDATALOC(jobs,2))
      inlv = INT(ZDATALOC(jobs,1))
      IF (icodmes == NGPSRO) THEN
        DO jw=1,inlv
          iwagon = iwagon+1
          SATBODY(iwagon,MDB_OBS_DNDZ_AT_ROBODY)         = ZWAGON(iw0+jw,6) !6 dN/dz in m-1
          SATBODY(iwagon,MDB_OBS_REFRACTIVITY_AT_ROBODY) = ZWAGON(iw0+jw,7) !7 refractivity
          SATBODY(iwagon,MDB_OBS_TVALUE_AT_ROBODY)       = ZWAGON(iw0+jw,8) !8 temperature
          SATBODY(iwagon,MDB_OBS_ZVALUE_AT_ROBODY)       = ZWAGON(iw0+jw,9) !9 geop. hgt
        ENDDO
      ENDIF
    ENDDO boucle_body_gnssro
    CALL putatdb('@SATBODY',-1,info,3)
  ENDIF

  DEALLOCATE(iobs_glob)
  DEALLOCATE(iwag_glob)

  IF (LHOOK) CALL DR_HOOK('BATOR_ECRBODY',1,ZHOOK_HANDLE)
  RETURN

!---------- Formats d'impressions -----------------------------
401 format(' Type d''obs. : ',I2,'   obs. numero ',I5, &
 & '   code parametre : ',I3)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_ecrbody

!======================================================================

SUBROUTINE bator_ecrerrstat(kpool)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

#include "bator_fonction.func.h"

  INTEGER(KIND=JPIM), INTENT(IN)     :: kpool
  INTEGER(KIND=JPIM)                 :: jobs, jw, j, jj, iotp, ioch, icodmes, icell
  INTEGER(KIND=JPIM)                 :: iovnm, inivo, istp, inumsat, inlv, iwagon
  INTEGER(KIND=JPIM),DIMENSION(2)    :: info
  INTEGER(KIND=JPIM),ALLOCATABLE     :: iobs_glob(:)
  REAL(KIND=JPRD)                    :: zpress
  REAL(KIND=JPRD),DIMENSION(JPNVS-1) :: zouave
  REAL(KIND=JPRD),DIMENSION(JPNVS)   :: zlogp
  LOGICAL                            :: llscat_uvbycell
  REAL(KIND=JPRD)                    :: ZHOOK_HANDLE

#include "openmp_obs.h"

! - 1 - initialisations
!--------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_ECRERRSTAT',0,ZHOOK_HANDLE)

  DO jj = 1,JPNVS
    zlogp(jj) = LOG(REF_STAT(jj,1))
  ENDDO
  DO jj = 1,JPNVS-1
    zouave(jj) =  1. / (zlogp(jj) - zlogp(jj+1))
  ENDDO

  ALLOCATE(iobs_glob(pool_balance_nobs(kpool)))
  iobs_glob(:) = pool_balance_iobs_loc2global(kpool)

! - 2 - initialisation table ERRSTAT
!-----------------------------------------
  info(1) = INBWAG    ! nb total de wagons
  info(2) = NUMPOOL
  CALL getatdb('@ERRSTAT',-1,info,2)  ! allocate ROBODY
  IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table ERRSTAT : ROBODY(',info(1),',',UBOUND(ROBODY,2),')'

! - 3 - init RER,PER defaut et FOE/OER vnumb(63)
!-------------------------------------------------
  ROBODY(1:INBWAG,MDBFOE) = RABSO
  ROBODY(1:INBWAG,MDBOER) = RABSO
  ROBODY(1:INBWAG,MDBFGE) = RABSO
  ROBODY(1:INBWAG,MDBRER) = 0.0_JPRD    ! pk9real:repres_error@errstat
  ROBODY(1:INBWAG,MDBPER) = 0.0_JPRD    ! pk9real:pers_error@errstat

! - 4 - sigmao
!--------------------------------------------------
  iwagon = 0
  boucle_obs : DO j=1,pool_balance_nobs(kpool)
    jobs = iobs_glob(j)
    ioch = INT(ZENT(jobs,NCIOCH))
    iotp = INT(ZENT(jobs,NCIOTP))
    icodmes = INT(ZDATALOC(jobs,2))

    istp = 1
    IF (iotp == NSCATT) THEN
      READ(CLSID(jobs),'(i8)') inumsat
    ELSEIF (iotp == NSATOB) THEN
      READ(CLSID(jobs),'(i8)') inumsat
      SELECT CASE (inumsat/100) ! code instrument
      CASE (0)
        istp = 1    ! meteosat
      CASE (2)
        istp = 2    ! goes
      CASE (1)
        istp = 3    ! gms
      CASE (4)
        istp = 4    ! sat indien
      CASE DEFAULT
        istp = 5 ! autres
      END SELECT
    ELSEIF (iotp == NSYNOP) THEN
      IF ((icodmes == NSHSCD).OR.(icodmes == NABSCD).OR. &
          (icodmes == NBSSCD).OR. &
        & (icodmes == NSHRED).OR.(icodmes == NATSHS)) istp=2
    ENDIF

    inlv = INT(ZDATALOC(jobs,1))
    boucle_wagon : DO jw=1,inlv
      iwagon = iwagon+1
      iovnm = INT(ZDATAWAG(iwagon,1))

! saisie des ecarts-type d'erreur de representativite et de persistance
!......................................................................

! saisie de l'ecart-type d'erreur d'obs. final
!......................................................................
      ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER) ! valeur par defaut
      IF ((iovnm == VARNO%Q) .AND. (iotp /= NSATEM)) THEN    ! humidite relative  synop/temp ! not satem for BAYRAD
        ROBODY(iwagon,MDBOER) = ZDATAWAG(iwagon,3)   ! pk9real:obs_error@errstat
        ROBODY(iwagon,MDBFOE) = ZDATAWAG(iwagon,3)   ! pk9real:final_obs_error@errstat
! Modification sigmao par le coefficient SIGMAO_COEF
        ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * SIGMAO_COEF(iotp)
        ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBFOE) * SIGMAO_COEF(iotp)
        CYCLE boucle_wagon
      ENDIF
<<<<<<< HEAD

=======
>>>>>>> mf-CY46T1_bf.02
! AEOLUS LIDAR WHLOS
      IF (iovnm ==  VARNO%LOS) THEN    ! WHLOS AEOLUS
        ROBODY(iwagon,MDBOER) = ZDATAWAG(iwagon,3)   ! pk9real:obs_error@errstat
        ROBODY(iwagon,MDBFOE) = ZDATAWAG(iwagon,3)   ! pk9real:final_obs_error@errstat
        CYCLE boucle_wagon
      ENDIF
<<<<<<< HEAD

=======
>>>>>>> mf-CY46T1_bf.02
! GROUND-BASED GPS
      IF (iovnm == VARNO%APDSS) THEN
        ROBODY(iwagon,MDBOER) = ZDATAWAG(iwagon,3)
! Modification sigmao par le coefficient SIGMAO_COEF
        ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * SIGMAO_COEF(iotp)
        ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)
        CYCLE boucle_wagon
      ENDIF
! NSCATT
      IF (iotp == NSCATT) THEN
        ! sigmao only for (u/v) onwards cy37t1/38t1
        IF (.NOT.ANY(iovnm==(/VARNO%SCATU,VARNO%SCATV/))) CYCLE boucle_wagon
        ROBODY(iwagon,MDBOER) = ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,JPNVS) !default obs error value, jpnvs last idx
        IF (ANY(inumsat==(/JPAMETOPA,JPAMETOPB,JPAMETOPC/))) & !CP same values for all ASCAT
         & ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,1)
        IF (inumsat==JPOOCEANSAT2) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,1)
        IF (inumsat==JPHHY2A) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,2)
        IF (inumsat==JPRISS) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,3)
        IF (inumsat==JPOSCATSAT1) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,4)
<<<<<<< HEAD
        ! ASCAT and KUSCAT cases: cellno dependency
        llscat_uvbycell=LSCAT_UVBYCELL(MSQBYCTP(icodmes)) 
        IF (llscat_uvbycell) icell=NINT(ZENTSUP(jobs,3))
        IF (llscat_uvbycell .AND. icodmes == NSCAT3) THEN
          IF (ASCAT_XYGRID==25000._JPRB) &
            & ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
                & ECTERR_ASCAT25_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_ASCAT25_UVBYCELL,DIM=1)), &
                                            & UBOUND(ECTERR_ASCAT25_UVBYCELL,DIM=1)),iovnm)
        ELSEIF (llscat_uvbycell .AND. icodmes == NSCAT6) THEN
          !IF ((/OSCAT_XGRID,OSCAT_YGRID/)==(/50000._JPRB,50000._JPRB/)) & !to activate if several resolutions later
          IF (inumsat==JPOOCEANSAT2) &
          ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
            & ECTERR_OSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_OSCAT50_UVBYCELL,DIM=1)), &
                                        & UBOUND(ECTERR_OSCAT50_UVBYCELL,DIM=1)),iovnm)
          IF (inumsat==JPHHY2A) &
          ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
            & ECTERR_HSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_HSCAT50_UVBYCELL,DIM=1)), &
                                        & UBOUND(ECTERR_HSCAT50_UVBYCELL,DIM=1)),iovnm)
          IF (inumsat==JPRISS) &
          ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
            & ECTERR_RSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_RSCAT50_UVBYCELL,DIM=1)), &
                                        & UBOUND(ECTERR_RSCAT50_UVBYCELL,DIM=1)),iovnm)
          IF (inumsat==JPOSCATSAT1) &
          ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
            & ECTERR_SSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_SSCAT50_UVBYCELL,DIM=1)), &
                                        & UBOUND(ECTERR_SSCAT50_UVBYCELL,DIM=1)),iovnm)
=======
        IF (inumsat==JPOOCEANSAT3) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,5)
        IF (inumsat==JPHHY2B) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,6)
        IF (inumsat==JPFCFOSAT) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,1)
        IF (inumsat==JPWFY3E) ROBODY(iwagon,MDBOER) =  ECTERO(NSCATT,MSQBYCTP(icodmes),iovnm,1)
        ! ASCAT and KUSCAT cases: cellno dependency
        llscat_uvbycell=LSCAT_UVBYCELL(MSQBYCTP(icodmes)) 
        IF (llscat_uvbycell) THEN
          icell=NINT(ZENTSUP(jobs,3))
          IF (icodmes == NSCAT3) THEN
            IF (ASCAT_XYGRID==25000._JPRD) &
              & ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
                  & ECTERR_ASCAT25_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_ASCAT25_UVBYCELL,DIM=1)), &
                                              & UBOUND(ECTERR_ASCAT25_UVBYCELL,DIM=1)),iovnm)
          ELSEIF (icodmes == NSCAT6) THEN
            !IF ((/OSCAT_XGRID,OSCAT_YGRID/)==(/50000._JPRD,50000._JPRD/)) & !to activate if several resolutions later
            IF (ANY(inumsat==(/JPOOCEANSAT2,JPOOCEANSAT3/))) &
            ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
              & ECTERR_OSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_OSCAT50_UVBYCELL,DIM=1)), &
                                          & UBOUND(ECTERR_OSCAT50_UVBYCELL,DIM=1)),iovnm)
            IF (ANY(inumsat==(/JPHHY2A,JPHHY2B/))) &
            ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
              & ECTERR_HSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_HSCAT50_UVBYCELL,DIM=1)), &
                                          & UBOUND(ECTERR_HSCAT50_UVBYCELL,DIM=1)),iovnm)
            IF (inumsat==JPRISS) &
            ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
              & ECTERR_RSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_RSCAT50_UVBYCELL,DIM=1)), &
                                          & UBOUND(ECTERR_RSCAT50_UVBYCELL,DIM=1)),iovnm)
            IF (inumsat==JPOSCATSAT1) &
            ROBODY(iwagon,MDBOER) = ROBODY(iwagon,MDBOER) * &
              & ECTERR_SSCAT50_UVBYCELL(MIN(MAX(icell,LBOUND(ECTERR_SSCAT50_UVBYCELL,DIM=1)), &
                                          & UBOUND(ECTERR_SSCAT50_UVBYCELL,DIM=1)),iovnm)
          ENDIF
>>>>>>> mf-CY46T1_bf.02
        ENDIF
        ROBODY(iwagon,MDBOER)=ANINT(ROBODY(iwagon,MDBOER)*PPSCAT_ECTERO_PRECIS)/PPSCAT_ECTERO_PRECIS
        ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)
        CYCLE boucle_wagon
! PAOB
      ELSEIF (iotp == NPAOB) THEN
        ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,1)
        DO jj=4,2,-1
          IF ( ZDATAWAG(iwagon,2) < PRPAOB(jj-1) ) THEN
            ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,jj)
            EXIT
          ENDIF
        ENDDO
! AIREP, SATOB, TEMP, PILOT
      ELSEIF ((iotp == NAIREP).OR.(iotp == NSATOB).OR. &
            & (iotp == NTEMP).OR.(iotp == NPILOT .AND. icodmes /= NDWLPCD)) THEN
        zpress = ZDATAWAG(iwagon,2)
        inivo = 0
        DO jj=JPNVS-1,1,-1 ! recherche du niveau de pression idoine
          IF (zpress > REF_STAT(jj+1,1) ) inivo = jj
        ENDDO
        IF (inivo == 0) THEN
          ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,jpnvs)
        ELSE
          ROBODY(iwagon,MDBOER) = zouave(inivo) * (&
                & (zlogp(inivo)-LOG(zpress))*ECTERO(iotp,istp,iovnm,inivo+1) + &
                & (LOG(zpress)-zlogp(inivo+1))*ECTERO(iotp,istp,iovnm,inivo))
        ENDIF
! Mode-S EHS temperature needs larger obs-error
        IF (icodmes == NMDEHS.AND.iovnm==2 ) THEN
           ROBODY(iwagon,MDBOER)=1.5_JPRB*ROBODY(iwagon,MDBOER)
        ENDIF
! DOPPLER WIND
      ELSEIF ((iotp == NRADAR).AND.(iovnm == VARNO%DOPP)) THEN
        ROBODY(iwagon,MDBOER) = (2._JPRD/3._JPRD)*& 
&        (2._JPRD/250000._JPRD*ZDATAWAG(iwagon,4) + 1._JPRD)
! RADAR RETRIEVAL RELATIVE HUMIDITY
      ELSEIF ((iotp == NRADAR).AND.(iovnm == VARNO%RH)) THEN
!      ROBODY(iwagon,MDBOER) = 0.2_JPRD
        ROBODY(iwagon,MDBOER) = 0.25_JPRD*ZDATAWAG(iwagon,4)/160000._JPRD + 0.15_JPRD
! BAYRAD
      ELSEIF (iotp == NSATEM) THEN ! BAYRAD
        IF (iovnm == VARNO%T)   ROBODY(iwagon,MDBOER) = 1.0_JPRB  ! T
        IF (iovnm == VARNO%Q)   ROBODY(iwagon,MDBOER) = 0.01_JPRB ! Q
        IF (iovnm == VARNO%RH)  ROBODY(iwagon,MDBOER) = 0.1_JPRB  ! RH
        ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)
! autres cas
      ELSE
        ROBODY(iwagon,MDBOER) = ECTERO(iotp,istp,iovnm,1)
      ENDIF

      ROBODY(iwagon,MDBFOE) = ROBODY(iwagon,MDBOER)

    ENDDO boucle_wagon
  ENDDO boucle_obs

  CALL putatdb('@ERRSTAT',-1,info,2)

  DEALLOCATE(iobs_glob)

  IF (LHOOK) CALL DR_HOOK('BATOR_ECRERRSTAT',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_ecrerrstat

!=======================================================================

SUBROUTINE bator_ecrgene(kpool,TabSlots,AnalysisDate)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

!USE BATOR_INIT_MOD
!USE YOMCMDDR, ONLY : NCD1OT, NCD1OD, NCD1TO, NCD1NUP, NCD1TSL_NUMSLOTS, &
! & NCD1SOH, NCD11DL, NCD11DV, NCD11DS, NCD11DLS, NCD11DVS, NCD11DSS, &
! & NLENCD1, NLENCD2, NCD1NL, NCD1LN, NCD2LND, NCD1TSL_INIT_DATE, &
! & NCD1TSL_INIT_TIME, NCD1TSL_END_DATE, NCD1TSL_END_TIME, NCD1TSL_WORDS, &
! & NCD1TSL_TIMESLOT_NO, NCD1DR, NTSL_STEPSIZE

  TYPE(TDATE),DIMENSION(:),INTENT(IN) :: TabSlots
  TYPE(TDATE),INTENT(IN)              :: AnalysisDate
  INTEGER(KIND=JPIM), INTENT(IN)      :: kpool
  INTEGER(KIND=JPIM)                  :: j, icd1soh, ioffset, nbarg, iargc
  INTEGER(KIND=JPIM),DIMENSION(2)     :: info
  INTEGER(KIND=jpim),DIMENSION(6)     :: t_date
  REAL(KIND=JPRD)                     :: ZHOOK_HANDLE
  CHARACTER(LEN=8)                    :: nomexpr

!xxxx pb pc + yomdb_vars.h
#include "yomdb_vars.h"
#include "openmp_obs.h"

  IF (LHOOK) CALL DR_HOOK('BATOR_ECRGENE',0,ZHOOK_HANDLE)

! - 1 - table DESC
!-----------------------------------------
  nbarg   = iargc()
  nomexpr = ""
  IF (nbarg > 0) CALL getarg(1,nomexpr)
  info(1) = 1
  info(2) = NUMPOOL
  CALL getatdb('@DESC',-1,info,2)  ! allocate ROBDDR
  IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'table DESC : ROBHDR(',info(1),',',UBOUND(ROBHDR,2),')'
  ROBHDR(1,MDB_EXPVER_AT_DESC) = TRANSFER(nomexpr,ROBHDR(1,MDB_EXPVER_AT_DESC))
  t_date = ReturnDateArray(AnalysisDate)
  ROBHDR(1,MDB_ANDATE_AT_DESC) = t_date(1)*10000+t_date(2)*100+t_date(3)
  ROBHDR(1,MDB_ANTIME_AT_DESC) = t_date(4)*10000+t_date(5)*100+t_date(6)
  IF (INBSLOT > 0) THEN
    t_date = ReturnDateArray(TabSlots(1))
    ROBHDR(1,MDB_INIDATE_AT_DESC)         = t_date(1)*10000+t_date(2)*100+t_date(3)
    ROBHDR(1,MDB_INITIME_AT_DESC)         = t_date(4)*10000+t_date(5)*100+t_date(6)
    ROBHDR(1,MLNK_DESC2TIMESLOT_INDEX(1)) = 0
    ROBHDR(1,MLNK_DESC2TIMESLOT_INDEX(2)) = INBSLOT
  ENDIF
  CALL putatdb('@DESC',-1,info,2)

! - 2 - table TIMESLOT_INDEX  pour utilisation de time_info.sql dans shuffle
!-----------------------------------------------------------------------------
  IF (INBSLOT > 0) THEN
    info(1) = INBSLOT
    info(2) = kpool
    CALL getatdb('@TIMESLOT_INDEX', -1, info, 2)
    DO j=1,INBSLOT
      t_date = ReturnDateArray(TabSlots(j+1))
      ROBHDR(j,MDB_TIMESLOT_AT_TIMESLOT_INDEX) = j
      ROBHDR(j,MDB_ENDDATE_AT_TIMESLOT_INDEX) = t_date(1)*10000+t_date(2)*100+t_date(3)
      ROBHDR(j,MDB_ENDTIME_AT_TIMESLOT_INDEX) = t_date(4)*10000+t_date(5)*100+t_date(6)
!x      ROBHDR(j,MLNK_TIMESLOT_INDEX2INDEX(2)) = icounts(jts)  voir odbtools
    ENDDO
    CALL PUTATDB('@TIMESLOT_INDEX', -1, info, 2)
  ENDIF

! - 2 - table DDRS  disparue
!-----------------------------------------
!  info(1) = NLENCD1 + NLENCD2
!  info(2) = NUMPOOL
!  CALL getatdb('@DDRS',-1,info,2)  ! allocate ROBDDR
!  IF(mctx_debug_proc > 0) WRITE(BATOUT,*) 'DDRS : ROBDDR(',info(1),',',UBOUND(ROBDDR,2),')'
!  ROBDDR(1:NLENCD1,MDB_DDRNO_AT_DDRS) = 1
!  ROBDDR(NLENCD1+1:NLENCD1+NLENCD2,MDB_DDRNO_AT_DDRS) = 2
!  DO j=1,NLENCD1
!    ROBDDR(j,MDB_WORDNO_AT_DDRS) = j
!  ENDDO
!  DO j=1,NLENCD2
!    ROBDDR(NLENCD1+j,MDB_WORDNO_AT_DDRS) = j
!  ENDDO
!  ROBDDR(NCD1OD,MDB_BULKDATA_AT_DDRS) = NDATE
!  ROBDDR(NCD1OT,MDB_BULKDATA_AT_DDRS) = NRESO*10000
!  ROBDDR(NCD1NUP,MDB_BULKDATA_AT_DDRS) = -1
!  ROBDDR(NCD1DR,MDB_BULKDATA_AT_DDRS) = ITNBOPO(kpool)
!  ROBDDR(NCD1TO,MDB_BULKDATA_AT_DDRS) = ITNBOPO(kpool)
!  ROBDDR(NCD11DL ,MDB_BULKDATA_AT_DDRS) = NO1DVLV
!  ROBDDR(NCD11DV ,MDB_BULKDATA_AT_DDRS) = NO1DVVA
!  ROBDDR(NCD11DS ,MDB_BULKDATA_AT_DDRS) = NO1DVSLV
!  ROBDDR(NCD11DLS,MDB_BULKDATA_AT_DDRS) = NO1DVLVS
!  ROBDDR(NCD11DVS,MDB_BULKDATA_AT_DDRS) = NO1DVVAS
!  ROBDDR(NCD11DSS,MDB_BULKDATA_AT_DDRS) = NO1DSLVS
!  CALL bator_initsoh(icd1soh)
!  ROBDDR(NCD1LN  ,MDB_BULKDATA_AT_DDRS) = NLENCD1
!  ROBDDR(NCD1NL  ,MDB_BULKDATA_AT_DDRS) = NLENCD2
!  ROBDDR(NCD1SOH ,MDB_BULKDATA_AT_DDRS) = icd1soh
!  ROBDDR(NLENCD1+NCD2LND,MDB_BULKDATA_AT_DDRS) = 0
!  IF (INBSLOT > 0) THEN
!    ROBDDR(NCD1TSL_NUMSLOTS ,MDB_BULKDATA_AT_DDRS) = INBSLOT
!    ROBDDR(NCD1TSL_WORDS ,MDB_BULKDATA_AT_DDRS) = NTSL_STEPSIZE ! init cep
!    ROBDDR(NCD1TSL_INIT_DATE ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(0,1)
!    ROBDDR(NCD1TSL_INIT_TIME ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(0,2)
!    ioffset = ROBDDR(NCD1TSL_WORDS ,MDB_BULKDATA_AT_DDRS)
!    DO j=1, INBSLOT
!      ROBDDR(NCD1TSL_TIMESLOT_NO+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = j
!      ROBDDR(NCD1TSL_END_DATE+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(j,1)
!      ROBDDR(NCD1TSL_END_TIME+ioffset*(j-1) ,MDB_BULKDATA_AT_DDRS) = IT_DATE_SLOT(j,2)
!    ENDDO
!  ENDIF
!  CALL putatdb('@DDRS',-1,info,2)

  IF (LHOOK) CALL DR_HOOK('BATOR_ECRGENE',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_ecrgene

!=======================================================================

SUBROUTINE bator_tables_sat(KPOOL,KTNBDATA,knbosat)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2010
!-------------------------------------------------------------

  INTEGER(KIND=JPIM),INTENT(IN)        :: KPOOL
  INTEGER(KIND=JPIM),DIMENSION(INBPOOL,JPNOTP,6),INTENT(IN) :: KTNBDATA
  INTEGER(KIND=JPIM),INTENT(IN)        :: knbosat
  INTEGER(KIND=JPIM),DIMENSION(3)      :: info
  INTEGER(KIND=JPIM)                   :: iobsat, j, jobs, iotp, icodmes
  INTEGER(KIND=JPIM),ALLOCATABLE       :: iobs_glob(:)

#include "openmp_obs.h"

  ALLOCATE(iobs_glob(pool_balance_nobs(kpool)))
  iobs_glob(:) = pool_balance_iobs_loc2global(kpool)

!  initialisation table SAT
!=========================================================
  info(1) = knbosat
  info(2) = NUMPOOL
  CALL getatdb('@SAT',-1,info,2)  ! allocate SATHDR
  IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation/liens table sat : ',info(1)
!x  SATHDR(:,:) = 0
  iobsat      = 0
  DO j=1,pool_balance_nobs(kpool)
    jobs    = iobs_glob(j)
    iotp    = INT(ZENT(jobs,NCIOTP))
    icodmes = INT(ZDATALOC(jobs,2))
    IF (icodmes == NGTHRB)   THEN                     ! ngthrb
      iobsat = iobsat + 1
!     SATHDR(iobsat,MLNK_SAT2ATOVS(2)) = 1
      SATHDR(iobsat,MLNK_SAT2RADIANCE(2)) = 1
    ELSEIF (iotp == NSATOB)  THEN                     ! satob
      iobsat = iobsat + 1
      SATHDR(iobsat,MLNK_SAT2SATOB(2)) = 1
    ELSEIF (iotp == NSCATT ) THEN                     ! scatt
      iobsat = iobsat + 1
      SATHDR(iobsat,MLNK_SAT2SCATT(2)) = 1
    ELSEIF (icodmes == NSSMI  ) THEN                  ! ssmi
      iobsat = iobsat + 1
      SATHDR(iobsat,MLNK_SAT2SSMI(2)) = 1
      SATHDR(iobsat,MLNK_SAT2RADIANCE(2)) = 1
    ELSEIF (iotp == NRADAR ) THEN                  ! radar
      iobsat = iobsat + 1
      SATHDR(iobsat,MLNK_SAT2RADAR(2)) = 1
!*DP*  limb -> gnssro
    ELSEIF (icodmes == NGPSRO  ) THEN               ! gnssro
      iobsat = iobsat + 1
      SATHDR(iobsat,MLNK_SAT2GNSSRO(2)) = 1
    ELSEIF (icodmes == NDWLPCD  ) THEN                  ! aeolus
      iobsat = iobsat + 1
      SATHDR(iobsat,MLNK_SAT2AEOLUS_HDR(2)) = 1
    ENDIF
  ENDDO
  CALL putatdb('@SAT',-1,info,2)

!  initialisation table AEOLUS_HDR
!=========================================================
  IF (KTNBDATA(kpool,NLIDAR,1) > 0) THEN
    info(1) = KTNBDATA(kpool,NLIDAR,1)
    info(2) = NUMPOOL
    info(3) = NDWLPCD*100+NLIDAR
    !print *, "initialisation de AEOLUS_HDR"
    CALL getatdb('@SATHDR',-1,info,3)   ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table aeolus_hdr : ',info(1)
    iobsat      = 0
    DO j=1,pool_balance_nobs(kpool)
      jobs    = iobs_glob(j)
      iotp    = INT(ZENT(jobs,NCIOTP))
      icodmes = INT(ZDATALOC(jobs,2))
      IF (icodmes == NDWLPCD  ) THEN                 ! aeolus
        iobsat = iobsat + 1
        SATHDR(iobsat,MDB_AEO_HDRFLAG_AT_AEOLUS_HDR)=0
        SATHDR(iobsat,MLNK_AEOLUS_HDR2AEOLUS_AUXMET(2))=1
        SATHDR(iobsat,MLNK_AEOLUS_HDR2AEOLUS_L2C(2))=1
      ENDIF
    ENDDO
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

<<<<<<< HEAD

=======
>>>>>>> mf-CY46T1_bf.02
!  initialisation table SATOB
!=========================================================
  IF (KTNBDATA(kpool,NSATOB,1)  > 0) THEN
    info(1) = KTNBDATA(kpool,NSATOB,1)
    info(2) = NUMPOOL
    info(3) = NSATOB
    CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table satob : ',info(1)
!x    SATHDR(:,:) = 0
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

!  initialisation table ATOVS
!=========================================================
! IF (KTNBDATA(kpool,NSATEM,2)+KTNBDATA(kpool,NSATEM,3) > 0) THEN
!   info(1) = KTNBDATA(kpool,NSATEM,2)+ KTNBDATA(kpool,NSATEM,3)
!   info(2) = NUMPOOL
!   info(3) = NGTHRB*100 + NSATEM
!   CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
!   IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table atovs : ',info(1)
!x    SATHDR(:,:) = 0
!   CALL putatdb('@SATHDR',-1,info,3)
! ENDIF

!  initialisation table SCATT
!=========================================================
  IF (KTNBDATA(kpool,NSCATT,1) > 0) THEN
    info(1) = KTNBDATA(kpool,NSCATT,1)
    info(2) = NUMPOOL
    info(3) = NSCATT
    CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table scatt : ',info(1)
!x    SATHDR(:,:) = 0  ! pas top
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

!  initialisation table SMMI
!=========================================================
  IF (KTNBDATA(kpool,NSATEM,4) > 0) THEN
    info(1) = KTNBDATA(kpool,NSATEM,4)
    info(2) = NUMPOOL
    info(3) = NSSMI*100 + NSATEM
    CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table ssmi : ',info(1)
!x    SATHDR(:,:) = 0  ! pas top
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

!  initialisation table RADAR
!=========================================================
  IF (KTNBDATA(kpool,NRADAR,1) > 0) THEN
    info(1) = KTNBDATA(kpool,NRADAR,1)
    info(2) = NUMPOOL
    info(3) = 1*100 + NRADAR
    CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table radar : ',info(1)
!x    SATHDR(:,:) = 0  ! pas top
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

!*DP*  LIMB -> GNSSRO
!  initialisation table GNSSRO
!=========================================================
  IF (KTNBDATA(kpool,NLIMB,2) > 0) THEN  ! NLIBM/NGPSRO
    info(1) = KTNBDATA(kpool,NLIMB,2)
    info(2) = NUMPOOL
    info(3) = NGPSRO*100 + NLIMB
    CALL getatdb('@SATHDR',-1,info,3)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table gnssro : ',info(1)
!TEST    SATHDR(:,:) = 0  pas top
    CALL putatdb('@SATHDR',-1,info,3)
  ENDIF

! initialisation table RADIANCE  (NGTHRB,SSMI)
!=================================================
  IF ((KTNBDATA(kpool,NSATEM,2)+KTNBDATA(kpool,NSATEM,3) > 0).or. &   ! ngthrb
    & (KTNBDATA(kpool,NSATEM,4) > 0)) THEN                            ! ssmi
    info(1) = KTNBDATA(kpool,NSATEM,2)+ KTNBDATA(kpool,NSATEM,3)+ KTNBDATA(kpool,NSATEM,4)
    info(2) = NUMPOOL
    CALL getatdb('@RADIANCE',-1,info,2)  ! allocate SATHDR
    IF (mctx_debug_proc > 0) WRITE(BATOUT,*) 'creation table radiance : ',info(1)
!TEST    SATHDR(:,:) = 0  pas top
    CALL putatdb('@RADIANCE',-1,info,2)
  ENDIF

<<<<<<< HEAD
=======

>>>>>>> mf-CY46T1_bf.02
  DEALLOCATE(iobs_glob)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_tables_sat


END MODULE BATOR_ECRITURES_MOD
!=======================================================================
