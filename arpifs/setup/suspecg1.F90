SUBROUTINE SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,PSPS,&
 &PSPSP,PSPOR,LDINOR,LDSPOR)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NSMAX    ,&
           &NSPEC2   ,NUMP     ,LSPQ     ,LSPO3    ,LSPL     ,&
           &LSPI     ,NFLSUR
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMCST   , ONLY : ROMEGA   ,RA
USE YOMCT0   , ONLY : LMESSP
USE YOMSTA   , ONLY : STTEM
USE YOMDYN   , ONLY : NLOSP
USE YOMMP    , ONLY : MYLEVS   ,NPSP

#ifdef DOC

!**** *SUSPECG1*  - Initialize the spectral fields using artificial data

!     Purpose.
!     --------
!           Initialize the spectral fields of the model

!**   Interface.
!     ----------
!        *CALL* *SUSPECG1(.....)*

!        Explicit arguments :
!        --------------------
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-09-18 from SUINIF (CY12R1 MPP version)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREE'.
!        Modified 00-02-23 by M. SZCZECH: added initialization of ozone. 
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


LOGICAL,   INTENT(IN)  :: LDINOR
LOGICAL,   INTENT(OUT) :: LDSPOR
REAL_B,    INTENT(OUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,    INTENT(OUT) :: PSPT  (:,:),PSPQ  (:,:)
REAL_B,    INTENT(OUT) :: PSPO3 (:,:)
REAL_B,    INTENT(OUT) :: PSPW  (:,:),PSPS  (:,:)
REAL_B,    INTENT(OUT) :: PSPSP (:),PSPOR(:)


! === END OF INTERFACE BLOCK ===
REAL_B :: ZREEL(NBDYSZ)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, IMHW, IN, INST, ISP, ISPI, J, JGL, JLEV,&
             &JLON, JMLOC, JN, JNM

!     LOCAL REAL SCALARS
REAL_B :: ZCC, ZQMAX, ZQMIN, ZSPFACTOR, ZSPVORM1





! CALCULATE 3D INPUT DATA (ROSSBY HAURWITZ WAVE)



! DEFINE WAVE
DO JLEV=1,NFLEVL
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    DO JN=IM,NSMAX
      ISP = NASM0(IM)+(JN-IM)*2
      PSPVOR(JLEV,ISP)=1.E-8_JPRB * IM * JN * MYLEVS(JLEV)&
       &/ ( REAL(NSMAX*NSMAX,JPRB) * REAL(NFLEVG,JPRB) )
      PSPDIV(JLEV,ISP)=_ZERO_
      IF (IM  /=  0) THEN
        PSPVOR(JLEV,ISP+1)=_ZERO_
        PSPDIV(JLEV,ISP+1)=_ZERO_
      ENDIF
    ENDDO
  ENDDO
ENDDO

IN=4
IMHW=3
DO JLEV=1,NFLEVL
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    IF (IM == IMHW) THEN
      PSPVOR(JLEV,NASM0(IM)+(IN-IM)*2)=2.E-6_JPRB
      GOTO 114
    ENDIF
  ENDDO
  114 continue
ENDDO

IF (NPSP == 1) THEN
  DO J=1,NSPEC2
    PSPSP(J)=_ZERO_
  ENDDO

! SOLVE LINEAR BALANCE EQUATION.

  ZCC=-_TWO_*ROMEGA*RA**2
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    IF ( IM < NSMAX .AND. IM  /=  0) THEN
      DO JN=IM,NSMAX-1
        ISPI = NASM0(IM)+(JN-IM)*2+1
        PSPSP(ISPI)=_ZERO_
      ENDDO
    ENDIF
  ENDDO
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    IF (IM  <  NSMAX) THEN
      INST=MAX(1,IM)
      DO JN=INST,NSMAX-1
        ISP=NASM0(IM)+(JN-IM)*2
        IF(JN > IM) THEN
          ZSPVORM1=1.E-8_JPRB * IM * (JN-1) / (REAL(NSMAX*NSMAX,JPRB)*&
           &REAL(NFLEVG,JPRB))
          IF ((IM == IMHW).AND.(JN-1) == IN) ZSPVORM1=2.E-6_JPRB
        ELSE
          ZSPVORM1=0._JPRB
        ENDIF
        IF ((IM == IMHW).AND.(JN+1) == IN) THEN
          ZSPFACTOR=2.E-6_JPRB
        ELSE
          ZSPFACTOR=1.E-8_JPRB*IM*(JN+1)/(REAL(NSMAX*NSMAX,JPRB)*&
           &REAL(NFLEVG,JPRB))
        ENDIF
        PSPSP(ISP)=ZCC/(JN*(JN+1))*(&
         &SQRT(REAL((2*JN-1)*(JN+IM)*(JN-IM),JPRB)/REAL(2*JN+1,JPRB))*&
         &(_ONE_+_ONE_/REAL(JN,JPRB))*_ONE_/REAL(2*JN-1,JPRB)*ZSPVORM1+&
         &SQRT(REAL((2*JN+3)*(JN-IM+1),JPRB)/&
         &REAL((2*JN+1)*(JN+IM+1),JPRB))*&
         &REAL(JN+IM+1,JPRB)/REAL(2*JN+3,JPRB)*ZSPFACTOR)&
         &*(_ONE_-_ONE_/REAL(JN+1,JPRB))
      ENDDO
    ENDIF
  ENDDO
  IF (NUMP > 0.AND. MYMS(1) == 0) THEN
    PSPSP(NASM0(0))=1.E5_JPRB
  ENDIF

ELSE

! PSPSP NOT USED FOR THIS PROCESS, RESET TO UNDEFINED VALUE

  DO J=1,NSPEC2
    PSPSP(J)=-999._JPRB
  ENDDO
ENDIF

IF( NLOSP == 0 )THEN

! CONVERT TO LN(PS)

  ZREEL(:)=_ZERO_
  CALL SPEREE(1,1,PSPSP,ZREEL)
  IF( LMESSP )THEN
    DO J=1,NGPTOT
      ZREEL(J)=LOG(ZREEL(J))
    ENDDO
  ELSE
    DO JGL=1,NDGL
      DO JLON=1,NLOEN(JGL)
        ZREEL(NSTAGP(JGL)+JLON)=LOG(ZREEL(NSTAGP(JGL)+JLON))
      ENDDO
    ENDDO
  ENDIF
  CALL REESPE(1,1,PSPSP,ZREEL)
ENDIF

! DEFINE TEMPERATURE AND HUMIDITY

DO JLEV=1,NFLEVL
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    DO JN=IM,NSMAX
      ISP = NASM0(IM)+(JN-IM)*2
      PSPT(JLEV,ISP)=1.E-05_JPRB * IM * JN * MYLEVS(JLEV)&
       &/ ( REAL(NSMAX*NSMAX,JPRB) * REAL(NFLEVG,JPRB) )
      IF( LSPQ )THEN
        PSPQ(JLEV,ISP)=1.E-09_JPRB * IM * JN * MYLEVS(JLEV)&
         &/ ( REAL(NSMAX*NSMAX,JPRB) * REAL(NFLEVG,JPRB) )
      ENDIF
      IF (IM  /=  0) THEN
        PSPT(JLEV,ISP+1)=_ZERO_
        IF( LSPQ )THEN
          PSPQ(JLEV,ISP+1)=_ZERO_
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDDO
ZQMIN= 0.25E-5_JPRB
ZQMAX= 0.01_JPRB
IF (NUMP > 0.AND. MYMS(1) == 0) THEN
  DO JLEV=1,NFLEVL
    PSPT(JLEV,NASM0(0))=STTEM(MYLEVS(JLEV))
    IF( LSPQ )THEN
      PSPQ(JLEV,NASM0(0))=ZQMIN+ (ZQMAX-ZQMIN)*&
       &MAX(_ZERO_,REAL(2*MYLEVS(JLEV),JPRB)/REAL(NFLEVG,JPRB)-_ONE_)
    ENDIF
  ENDDO
ENDIF

! DEFINE OROGRAPHY

IF( LDINOR )THEN
  PSPOR(:)=_ZERO_
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    DO JN=IM,NSMAX
      ISP = NASM0(IM)+(JN-IM)*2
      PSPOR(ISP)=1.E-05_JPRB * IM * JN  /  REAL(NSMAX*NSMAX,JPRB)
      IF (IM  /=  0) THEN
        PSPOR(ISP+1)=_ZERO_
      ENDIF
    ENDDO
  ENDDO
  IF (NUMP > 0.AND. MYMS(1) == 0) THEN
    PSPOR(NASM0(0))=1000._JPRB
  ENDIF
  LDSPOR=.TRUE.
ENDIF

! OZONE 

IF (LSPO3) THEN
  DO JLEV=1,NFLEVL
    DO JNM=1,NSPEC2
      PSPO3(JLEV,JNM)=_ZERO_
    ENDDO
  ENDDO
ENDIF

! LIQUID WATER

IF (LSPL) THEN
  DO JLEV=1,NFLEVL
    DO JNM=1,NSPEC2
      PSPW(JLEV,JNM)=_ZERO_
    ENDDO
  ENDDO
ENDIF

! ICE

IF (LSPI) THEN
  DO JLEV=1,NFLEVL
    DO JNM=1,NSPEC2
      PSPS(JLEV,JNM)=_ZERO_
    ENDDO
  ENDDO
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPECG1
