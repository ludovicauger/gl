SUBROUTINE PPOBSN(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,KFLEVG,PALTI,POROG,&
 & PTF5,PTSF5,KDPP,PXPP,GOM)
!****-------------------------------------------------------------------
!****   PPOBSN : CANARI SURFACE POST-PROCESSING FOR SNOW
!****-------------------------------------------------------------------
!***  PURPOSE : FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSER
!***  -------
!**   INTERFACE
!**   ---------
!**   CALL PPOBSN(...)

!     WHERE KDLEN   : FIRST DIMENSION (OBSERVATIONS)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS
!           KDCOUNT : SECOND DIMENSION (Data)
!           CDPAR   : PARAMETER FOR POST-PROCESSING
!           PINTH   : INTERPOLATION HEIGHT
!           KCOUNT  : COUNTER OF DATA PER OBS
!           PALTI   : OBS. OROGRAPHY
!           POROG   : MODEL OROGRAPHY
!           PTF5    : T AT MODEL FULL LEVELS
!           PTSF5   : MODEL'S SURFACE TEMPERATURE
!           KDPP    : Number of fields, dimension of PXPP.
!           PXPP    : POST-PROCESSED VALUES

!     PPOBSN IS CALLED FOR SYNOP FROM SURFACEO

!**   METHOD :  TAKES INTO ACCOUNT THE DIFFERENCE BETWEEN REAL SURFACE
!     ------    AND MODEL SURFACE

!**   EXTERNALS : NONE
!     ---------

!     AUTHOR.
!     -------
!      B. URBAN 97-02-20

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      F. Taillefer : 30-04-10 Delete BU snow clim operator (for CY36T2)
!      J.Hague      : 21-04-11 YDGOM Derived Type added
!      A.Geer       : 26-03-12 GOM modernisation
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LCANARI
USE YOMDB
USE GOM_MOD , ONLY : TYPE_GOM, GOM_GET, GID

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALTI(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSF5(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(KDLEN,KDCOUNT,KDPP) 
TYPE(TYPE_GOM) ,INTENT(IN) :: GOM

!-----------------------------------------------------------------------
!     ZSNS    : HAUTEUR DE NEIGE.
!     ZRRRR   : PRECIPITATIONS LIQUIDES
!     ZRRSN   : PRECIPITATIONS NEIGEUSES

REAL(KIND=JPRB) :: ZSNS(KDLEN,1)
REAL(KIND=JPRB) :: ZRRSN(KDLEN,1),        ZRRRR(KDLEN,1)

REAL(KIND=JPRB) :: ZHUGE

INTEGER(KIND=JPIM) :: ILEN, IPOSM, IST, JROF, IMXCNT

LOGICAL::LLGOT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('PPOBSN',0,ZHOOK_HANDLE)

!**---------------------------------------------------------------------
!**  1.  REMPLISSAGE DES TABLEAUX LOCAUX
!**      -------------------------------

ZHUGE=-HUGE(ZHUGE)
IST = 1
ILEN=KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT == 0 .AND. LHOOK) CALL DR_HOOK('PPOBSN',1,ZHOOK_HANDLE)
IF(IMXCNT == 0) RETURN

IF ( .NOT. LCANARI ) THEN
  DO JROF = IST , ILEN
    PXPP(JROF,1,1) = 0.0_JPRB
  ENDDO
  IF (LHOOK) CALL DR_HOOK('PPOBSN',1,ZHOOK_HANDLE)
  RETURN
ENDIF

DO JROF = IST , ILEN
  IPOSM = ROBHDR(JROF,MDB_MAPOMM_AT_INDEX)

  LLGOT = GOM_GET(GOM, IPOSM, GID%SG_F,    ZSNS(JROF,:),  LD_NO_MULTIPOINT=.TRUE.)
  LLGOT = GOM_GET(GOM, IPOSM, GID%X2_PRWA, ZRRRR(JROF,:), LD_NO_MULTIPOINT=.TRUE.)
  LLGOT = GOM_GET(GOM, IPOSM, GID%X2_PRSN, ZRRSN(JROF,:), LD_NO_MULTIPOINT=.TRUE.)
ENDDO

!**---------------------------------------------------------------------
!**  - 2 - ANALYSE PROPREMENT DITE.
!**        -----------------------

DO JROF = IST , ILEN

  IF (CDPAR == 'SN') THEN
    PXPP(JROF,1,1) = ZSNS(JROF,1)

  ELSEIF (CDPAR == 'RR') THEN

!  ZRRRR est le flux de precipitations non-neigeuses cumulees sur la meme
!  duree que l'observation
!  ZRRSN est le flux de precipitations neigeuses cumulees sur la meme
!  duree que l'observation

    PXPP(JROF,1,1) = ZRRRR(JROF,1) + ZRRSN(JROF,1)

!CCCCC  Pb a resoudre  (cf BU)
!               IF(ZRRPP(JOBS,JNOB) + ZRNPP(JOBS,JNOB).NE.0) THEN
!C S'il y a des RR totales dans le modele, la version modele de RR
!C total est la version modele du RR neigeux
!C incrementee par l'observation RR total ponderee par la proportion
!C de RR non neigeux du modele
!                  ZRRPP(JOBS,JNOB) = ZRNPP(JOBS,JNOB)/
!     S             (ZRRPP(JOBS,JNOB) + ZRNPP(JOBS,JNOB))*
!     S             ROBSAR(IPOSRR(JOBS,JNOB)+NCMVAR)+ZRRPP(JOBS,JNOB)
!                ELSE
!C S'il n'y a pas de RR totales dans le modele,
!C la version modele de RR total est egale a l'observation RR total
!                 ZRRPP(JOBS,JNOB) = ROBSAR(IPOSRR(JOBS,JNOB)+NCMVAR)
!              ENDIF
!CCCCC

  ELSE
    WRITE(NULOUT,'('' *** ERROR IN PPOBSN'')')
    WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
  ENDIF

ENDDO

!**---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSN',1,ZHOOK_HANDLE)
END SUBROUTINE PPOBSN
