SUBROUTINE CALVER(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,KDLEN,KDBDY,KSET,KMXCOUNT,KPNLV,PRES,KCOUNT,PRESF5)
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
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : ROMEGA   ,RD
USE YOMANCS  , ONLY : RMDI
USE YOMDB
USE QALBAR   , ONLY : LRESCPL
USE QALORI   , ONLY : QCAOBS   ,QCAOBSET
USE QACOST   , ONLY : TYPE_QACOST
USE VARNO_MODULE, ONLY : VARNO
USE GOM_MOD  , ONLY : TYPE_GOM, GOM, GOM_GET, GID
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE OBSOP_SETS, ONLY: TYPE_SET_INFO
USE ODB_INTERFACE, ONLY: AVIEW

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: YDGP5      ! Model variables at observation locations
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPNLV(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES(KDLEN,KMXCOUNT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDGP5%NFLEVG) 

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPHI(0:YDGP5%NFLEVG,1) , ZHUM(0:YDGP5%NFLEVG,1) , ZSTRET(2)

INTEGER(KIND=JPIM) :: IPOSM, IBODY, IGPTSK, IPOS,&
 & INUMB, IPB, JJPB, JOBS, JWAG

TYPE(TYPE_QACOST)  :: YLCOST

LOGICAL :: LLGOT

REAL(KIND=JPRB) :: Z_PRESLOG(1), ZA, ZA2, ZB, ZKZ, ZLAT, ZNU2, ZQVAL, ZRCORI(1)
REAL(KIND=JPRB) :: ZSST(1), ZT2(1), ZSN(1), ZH2(1), ZV1(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cainsu.intfb.h"

#include "qavari.func.h"
!#include "openmp_obs.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CALVER',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGP5%NFLEVG)
!-----------------------------------------------------------------------

IGPTSK = 1
ZQVAL  = RMDI

!-----------------------------------------------------------------------
!  - 1 -  Interpolation verticale du guess aux points d'obs.
!         --------------------------------------------------

IF ( .NOT. LRESCPL  .AND. LHOOK) CALL DR_HOOK('CALVER',1,ZHOOK_HANDLE)
IF ( .NOT. LRESCPL ) RETURN

!  - 1.1 -  boucle sur les obs.

! AJGDB: Previously accessed via a use statement from the now-vanished YOMOBSET , ONLY : MLNSET
! When refactored for OOPS, this should probably just be YDGP5%NDLEN (see hop):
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

!  localisation verticale de l'obs.
!  --------------------------------

    IF (PRES(JOBS,JWAG) >= PRESF5(JOBS,NFLEVG)) THEN
      IPB=0
    ELSE
      DO JJPB = NFLEVG-1 , 1 , -1
        IPB = JJPB + 1
        IF (PRES(JOBS,JWAG) > PRESF5(JOBS,JJPB)) GOTO 102
      ENDDO
      IPB = 1
      102 CONTINUE
    ENDIF

!  on remplit les verticales d'erreur de hu et de phi
!  et des champs de surface
!  --------------------------------------------------

    LLGOT = GOM_GET(GOM, IPOSM, GID%EH,  ZHUM(1:NFLEVG,:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EZ,  ZPHI(1:NFLEVG,:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EST, ZSST(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%ESN, ZSN(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%ET2, ZT2(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EH2, ZH2(:))
    LLGOT = GOM_GET(GOM, IPOSM, GID%EV1, ZV1(:))

    INUMB = ROBODY%DATA(IBODY,ROBODY%varno_at_body)

!   on ne veut pas de Q et de pwc pour le moment

    IF ( INUMB == VARNO%PWC   .AND. LHOOK) CALL DR_HOOK('CALVER',1,ZHOOK_HANDLE)
    IF ( INUMB == VARNO%PWC  ) RETURN
    IF ( INUMB == VARNO%Q  .AND. LHOOK) CALL DR_HOOK('CALVER',1,ZHOOK_HANDLE)
    IF ( INUMB == VARNO%Q ) RETURN

    IF ( INUMB == VARNO%RH ) THEN

!  interpolation du champ d'humidite
!  ----------------------------------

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

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CALVER',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CALVER
