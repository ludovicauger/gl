<<<<<<< HEAD
SUBROUTINE CALVER(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,KDLEN,KDBDY,KSET,KMXCOUNT,KPNLV,PRES,KCOUNT,PRESF5)
=======
SUBROUTINE CALVER(ROBHDR,ROBODY,YDGP5,KDLEN,KDBDY,KSET,KMXCOUNT,KPNLV,PRES,KCOUNT,PRESF5,KCMXXX)
>>>>>>> mf-CY46T1_bf.02
!-----------------------------------------------------------------------
! Vertical interpolation of the model errors to observation points.
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!   PRESF5 :  FULL LEVEL PRESSURE VALUES AT OBS POINTS OF SET KSET
!   PRES   :  PRESSURE LEVELS OF OBS

!   KCOUNT :  NUMBER OF OBS TO TREAT IN A GIVEN SET

!**   MODIFICATIONS
!     -------------
!           J. Hague      21-03-2011  YDGOM Derived type added
!           F. Taillefer  05-01-2012  use new QACOST type structure
!     A. Geer         26-Mar-2012 : GOM modernisation
!     A. Geer         12-Oct-2015   Temporarily broken during OOPS obsop refactoring
!     A. Geer         08-Mar-2016   GOM_GETs commented out - expecting use of gom_plus now.
!     D.Puech     03/2019  Cleaning 
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : ROMEGA   ,RD
USE YOMANCS  , ONLY : RMDI
USE QALBAR   , ONLY : LRESCPL
USE QALORI   , ONLY : RCALPH, RC2M1, RC2P1, ZUS2C
USE YOMCT0   , ONLY : LELAM
USE QACOST   , ONLY : TYPE_QACOST
USE VARNO_MODULE, ONLY : VARNO
<<<<<<< HEAD
USE GOM_MOD  , ONLY : TYPE_GOM, GOM, GOM_GET, GID
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE OBSOP_SETS, ONLY: TYPE_SET_INFO
USE ODB_INTERFACE, ONLY: AVIEW
=======
USE GOM_PLUS           , ONLY : TYPE_GOM_PLUS
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW
>>>>>>> mf-CY46T1_bf.02

!-----------------------------------------------------------------------

IMPLICIT NONE

<<<<<<< HEAD
TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: YDGP5      ! Model variables at observation locations
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU
=======
TYPE(TYPE_GOM_PLUS)       ,INTENT(IN)    :: YDGP5
TYPE(IFS_DBASE_VIEW)     , INTENT(INOUT) :: ROBHDR,ROBODY
>>>>>>> mf-CY46T1_bf.02
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPNLV(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDGP5%NFLEVG) 
<<<<<<< HEAD

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPHI(0:YDGP5%NFLEVG,1) , ZHUM(0:YDGP5%NFLEVG,1) , ZSTRET(2)

INTEGER(KIND=JPIM) :: IPOSM, IBODY, IGPTSK, IPOS,&
=======
INTEGER(KIND=JPIM),INTENT(IN)    :: KCMXXX 

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPHI(0:YDGP5%NFLEVG,1) , ZHUM(0:YDGP5%NFLEVG,1) 
REAL(KIND=JPRB) :: ZSTRET(2), ZRMU, ZMUDEN, ZGM

INTEGER(KIND=JPIM) :: IBODY, ICMXXX, IGPTSK, &
>>>>>>> mf-CY46T1_bf.02
 & INUMB, IPB, JJPB, JOBS, JWAG

TYPE(TYPE_QACOST)  :: YLCOST

REAL(KIND=JPRB) :: Z_PRESLOG(1), ZA, ZA2, ZB, ZKZ, ZLAT, ZNU2, ZQVAL, ZRCORI(1)
REAL(KIND=JPRB) :: ZSST(1), ZT2(1), ZSN(1), ZH2(1), ZV1(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cainsu.intfb.h"

#include "qavari.func.h"
<<<<<<< HEAD
!#include "openmp_obs.h"
=======
>>>>>>> mf-CY46T1_bf.02

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CALVER',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGP5%NFLEVG)
!-----------------------------------------------------------------------

<<<<<<< HEAD
IGPTSK = 1
ZQVAL  = RMDI

=======
>>>>>>> mf-CY46T1_bf.02
!-----------------------------------------------------------------------
!  - 1 -  Interpolation verticale du guess aux points d'obs.
!         --------------------------------------------------

IF ( LRESCPL ) THEN

  IGPTSK = 1
  ZQVAL  = RMDI
  ICMXXX = KCMXXX

!  - 1.1 -  boucle sur les obs.

! AJGDB: Previously accessed via a use statement from the now-vanished YOMOBSET , ONLY : MLNSET
! When refactored for OOPS, this should probably just be YDGP5%NDLEN (see hop):
<<<<<<< HEAD
!DO JOBS = 1 , 0
DO JOBS = 1 , KDLEN
!  IPOSM     = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
  IPOSM     = ROBHDR%DATA(JOBS,ROBHDR%MAPOMM_AT_INDEX)
  LLGOT     = GOM_GET(GOM, IPOSM, GID%CORI, ZRCORI)
  ZRCORI(1) = MAX( ZRCORI(1), ROMEGA )
!  ZLAT      = ROBHDR(JOBS,MDBLAT)
  ZLAT      = ROBHDR%DATA(JOBS,ROBHDR%LAT_AT_HDR)
  IPOS      = QCAOBSET(KSET,JOBS)
  ZSTRET(1) = QCAOBS(1,IPOS)
  ZSTRET(2) = QCAOBS(2,IPOS)

!  - 1.2 -  boucle sur les wagons

  DO JWAG = 1 , KCOUNT(JOBS)
    IBODY = ROBODY%MLNKH2B(JOBS)+KPNLV(JOBS,JWAG)-1
    Z_PRESLOG(1) = LOG(PRES(JOBS,JWAG))
    CALL CAINSU(ZLAT,Z_PRESLOG,ZSTRET,1,YLCOST)
    ZKZ  = YLCOST%PPOVZ(1)
    ZA2  = YLCOST%PPOHZ(0)**2
    ZNU2 = YLCOST%PRNU(0)**2
=======

  DO JOBS = 1 , KDLEN
! AJGDB DO JOBS = 1 , MLNSET(KSET)
    ZRCORI(1)    = YDGP5%CORI(JOBS,1)
    ZRCORI(1) = MAX( ZRCORI(1), ROMEGA )
    ZLAT      = ROBHDR%HDR%LAT(JOBS)
    ZGM = 3.5_JPRB
    IF ( .NOT. LELAM ) THEN
      ZRMU   = SIN(ROBHDR%HDR%TRLAT(JOBS))
      ZMUDEN = RC2P1 + ZRMU * RC2M1
      ZGM    = ZMUDEN * ZUS2C
    ENDIF
    ZSTRET(2) = EXP( RCALPH * (1.0_JPRB/ZGM - ZGM) )
    ZSTRET(1) = ZSTRET(2)**2

!  - 1.2 -  boucle sur les wagons

    DO JWAG = 1 , KCOUNT(JOBS)
      IBODY = ROBODY%REPORT_START_ROW(JOBS)+KPNLV(JOBS,JWAG)-1
      Z_PRESLOG(1) = LOG(PRES(JOBS,JWAG)) ! dp PRES(JOBS,JWAG)=ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)
      CALL CAINSU(ZLAT,Z_PRESLOG,ZSTRET,1,YLCOST)
      ZKZ  = YLCOST%PPOVZ(1)
      ZA2  = YLCOST%PPOHZ(0)**2
      ZNU2 = YLCOST%PRNU(0)**2
>>>>>>> mf-CY46T1_bf.02

!  localisation verticale de l'obs.
!  --------------------------------

      DO JJPB = 1,NFLEVG
        IPB = JJPB
        IF (PRES(JOBS,JWAG) < PRESF5(JOBS,JJPB)) EXIT
      ENDDO
      IF (PRES(JOBS,JWAG) > PRESF5(JOBS,NFLEVG)) IPB=0

!  on remplit les verticales d'erreur de hu et de phi
!  et des champs de surface
!  --------------------------------------------------

<<<<<<< HEAD
    LLGOT = GOM_GET(GOM, IPOSM, GID%EH,  ZHUM(1:NFLEVG,:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EZ,  ZPHI(1:NFLEVG,:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EST, ZSST(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%ESN, ZSN(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%ET2, ZT2(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EH2, ZH2(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EV1, ZV1(:))

    INUMB = ROBODY%DATA(IBODY,ROBODY%varno_at_body)
=======
      ZHUM(1:NFLEVG,1) = YDGP5%EH(JOBS,1:NFLEVG,1)
      ZPHI(1:NFLEVG,1) = YDGP5%EZ(JOBS,1:NFLEVG,1)
      ZSST(1) = YDGP5%EST(JOBS,1)
      ZSN(1) = YDGP5%ESN(JOBS,1)
      ZT2(1) = YDGP5%ET2(JOBS,1)
      ZH2(1) = YDGP5%EH2(JOBS,1)
      ZV1(1) = YDGP5%EV1(JOBS,1)

      INUMB = ROBODY%BODY%VARNO(IBODY)
>>>>>>> mf-CY46T1_bf.02

!   on ne veut pas de Q et de pwc pour le moment
      IF (( INUMB /= VARNO%PWC).AND.( INUMB /= VARNO%Q)) THEN

!  interpolation du champ d'humidite
!  ----------------------------------
        IF ( INUMB == VARNO%RH ) THEN

          IF ( IPB == 1 ) THEN
!  l'obs. se trouve au-dessus du dernier niveau du modele.
            ZQVAL = ZHUM(1,1)
          ELSEIF ( IPB == 0 ) THEN
!  l'obs. se trouve au-dessous du dernier niveau du modele.
            ZQVAL = ZHUM(NFLEVG,1)
          ELSE
!  cas normal : on interpole l'humidite lineairement en log(p)
            ZA    = (ZHUM(IPB-1,1)-ZHUM(IPB,1))/&
             & LOG(PRESF5(JOBS,IPB-1)/PRESF5(JOBS,IPB))  
            ZB    = ZHUM(IPB,1)-ZA*LOG(PRESF5(JOBS,IPB))
            ZQVAL = ZA*LOG(PRES(JOBS,JWAG)) + ZB
          ENDIF

        ELSEIF ( INUMB == VARNO%U .OR. INUMB == VARNO%V .OR.&
           & INUMB == VARNO%Z .OR. INUMB == VARNO%DZ .OR.&
           & INUMB == VARNO%T                         ) THEN

!  interpolation du champ de geopotentiel
!  ---------------------------------------

          IF ( IPB == 1 ) THEN
! l'obs se trouve au-dessus du dernier niveau du modele
            ZQVAL = ZPHI(1,1)
          ELSEIF ( IPB == 0 ) THEN
! l'obs se trouve au-dessous du dernier niveau du modele
            ZQVAL = ZPHI(NFLEVG,1)
          ELSE
! cas normal : on interpole le geopotentiel lineairement en log(p)
            ZA    = (ZPHI(IPB-1,1)-ZPHI(IPB,1))/&
             & LOG(PRESF5(JOBS,IPB-1)/PRESF5(JOBS,IPB))
            ZB    = ZPHI(IPB,1)-ZA*LOG(PRESF5(JOBS,IPB))
            ZQVAL = ZA*LOG(PRES(JOBS,JWAG)) + ZB
          ENDIF

        ENDIF

!  calcul et saisie de la valeur finale dans ROBODY
!  ------------------------------------------------
<<<<<<< HEAD
    IF ( INUMB == VARNO%RH ) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZQVAL
    ELSEIF ( INUMB == VARNO%U) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = FSIGU(ZQVAL/ZRCORI(1),ZA2,ZNU2)
      ROBODY%DATA(IBODY+1,ROBODY%fg_error_at_errstat) = ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat)
    ELSEIF ( INUMB == VARNO%Z .OR. INUMB == VARNO%DZ  ) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZQVAL
    ELSEIF ( INUMB == VARNO%T) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = FSIGT(ZQVAL/RD,ZKZ)
    ELSEIF ( INUMB == VARNO%TS) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZSST(1)
    ELSEIF ( INUMB == VARNO%SDEPTH .OR. INUMB == VARNO%RR .OR.&
       & INUMB == VARNO%SFALL                          ) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZSN(1)
    ELSEIF ( INUMB == VARNO%RH2M) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZH2(1)
    ELSEIF ( INUMB == VARNO%T2M) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZT2(1)
    ELSEIF ( INUMB == VARNO%U10M) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZV1(1)
      ROBODY%DATA(IBODY+1,ROBODY%fg_error_at_errstat) = ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat)
    ELSEIF ( INUMB == VARNO%SCATU) THEN
      ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat) = ZV1(1)
      ROBODY%DATA(IBODY+1,ROBODY%fg_error_at_errstat) = ROBODY%DATA(IBODY,ROBODY%fg_error_at_errstat)
    ELSE
      WRITE(NULOUT,FMT='('' Erreur dans CALVER '')')
      CALL ABOR1('CALVER')
    ENDIF

!  - 1.3 -  fin de la boucle sur les wagons

  ENDDO

!  - 1.4 -  fin de la boucle sur les obs.

ENDDO
=======
        IF ( INUMB == VARNO%RH ) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZQVAL
        ELSEIF ( INUMB == VARNO%U) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = FSIGU(ZQVAL/ZRCORI(1),ZA2,ZNU2)
          ROBODY%ERRSTAT%FG_ERROR(IBODY+1) = ROBODY%ERRSTAT%FG_ERROR(IBODY)
        ELSEIF ( INUMB == VARNO%Z .OR. INUMB == VARNO%DZ  ) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZQVAL
        ELSEIF ( INUMB == VARNO%T) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = FSIGT(ZQVAL/RD,ZKZ)
        ELSEIF ( INUMB == VARNO%TS) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZSST(1)
        ELSEIF ( INUMB == VARNO%SDEPTH .OR. INUMB == VARNO%RR .OR.&
           & INUMB == VARNO%SFALL                          ) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZSN(1)
        ELSEIF ( INUMB == VARNO%RH2M) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZH2(1)
        ELSEIF ( INUMB == VARNO%T2M) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZT2(1)
        ELSEIF ( INUMB == VARNO%U10M) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZV1(1)
          ROBODY%ERRSTAT%FG_ERROR(IBODY+1) = ROBODY%ERRSTAT%FG_ERROR(IBODY)
        ELSEIF ( INUMB == VARNO%SCATU) THEN
          ROBODY%ERRSTAT%FG_ERROR(IBODY) = ZV1(1)
          ROBODY%ERRSTAT%FG_ERROR(IBODY+1) = ROBODY%ERRSTAT%FG_ERROR(IBODY)
        ELSE
          WRITE(NULOUT,FMT='('' Erreur dans CALVER '')')
          CALL ABOR1('CALVER')
        ENDIF

      ENDIF ! IF (( INUMB /= VARNO%PWC).AND.( INUMB /= VARNO%Q)) THEN
    ENDDO !  - 1.3 -  fin de la boucle sur les wagons

  ENDDO !  - 1.4 -  fin de la boucle sur les obs.

ENDIF   ! IF ( LRESCPL ) THEN
>>>>>>> mf-CY46T1_bf.02

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CALVER',1,ZHOOK_HANDLE)

END SUBROUTINE CALVER
