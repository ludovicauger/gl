SUBROUTINE PPOBSN(YDGP5,KLEN,KDCOUNT,CDPAR,KCOUNT,KDPP,PXPP)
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
!      A.Geer         12-Aug-2015 Pre-OOPS: now get things from GOM-PLUS, not GOM
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LCANARI
USE YOMDB
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_GOM_PLUS),INTENT(IN) :: YDGP5
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(KLEN,KDCOUNT,KDPP) 


!-----------------------------------------------------------------------
!     ZSNS    : HAUTEUR DE NEIGE.
!     ZRRRR   : PRECIPITATIONS LIQUIDES
!     ZRRSN   : PRECIPITATIONS NEIGEUSES

REAL(KIND=JPRB) :: ZHUGE

INTEGER(KIND=JPIM) :: ILEN, IST, JROF, IMXCNT

LOGICAL::LLGOT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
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

!**---------------------------------------------------------------------
!**  - 2 - ANALYSE PROPREMENT DITE.
!**        -----------------------

DO JROF = IST , ILEN

  IF (CDPAR == 'SN') THEN
    PXPP(JROF,1,1) = YDGP5%SN(JROF,IH)
  ELSEIF (CDPAR == 'RR') THEN
    !  ZRRRR est le flux de precipitations non-neigeuses cumulees sur la meme
    !  duree que l'observation
    !  ZRRSN est le flux de precipitations neigeuses cumulees sur la meme
    !  duree que l'observation
    PXPP(JROF,1,1) = YDGP5%RRR(JROF,IH) + YDGP5%RSN(JROF,IH)
  ELSE
    WRITE(NULOUT,'('' *** ERROR IN PPOBSN'')')
    WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
  ENDIF

ENDDO

!**---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSN',1,ZHOOK_HANDLE)

END SUBROUTINE PPOBSN
