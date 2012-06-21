SUBROUTINE FGPHD(KFIELDS,KM,KDGL,KSL,PFBUF,PSP,KPTRDIV,KPTRU,KPTRV,KPTRSC)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGNH    ,NFLEVL   ,&
            &NFTHER   ,NFPASS   ,LVOR     ,LSPQ    ,LSPO3
USE YOMDYN   , ONLY : RCORDIT  ,HDFRVOR  ,HDFRT    ,HDFRQ    ,&
           &HDFRO3   ,HDFRSV   
USE YOMGEM   , ONLY : NDGLU
USE YOMLEG   , ONLY : RACTHE
USE YOMMP    , ONLY : MYSETV   ,NPTRLL   ,NPSP
USE YOMFHD   , ONLY : RKDMN    ,RKVMN    ,RKTMN    ,RKQMN    ,&
            &RKO3MN   ,RKSMN    ,RPWEN1   ,RPWEN2   ,RPWES1   ,&
            &RPWES2   ,RFHDVR   ,RFHDDV   ,RFHDT    ,RFHDQ    ,&
            &RFHDO3   ,&
            &RFHDSV   ,RSCR     ,RSCRV    ,RSCRT    ,RSCRQ    ,&
            &RSCRO3   ,RSCRS    ,RFDAL    ,RFVAL    ,RFTAL    ,&
            &RFQAL    ,RFO3AL   ,RFSAL

#ifdef DOC

!**** *FGPHD* - Fourier space horizontal diffusion

!     Purpose.
!     --------
!            FOURIER SPACE HORIZONTAL DIFFUSION
!
! For the Fourier Horizontal Diffusion Calculation we need to solve
! a system of equations. In it, Bondary Conditions at the Poles
! are required. That is the reason why dim=2 of PFBUF & PSP is 0:KDGL+1
! Please note that, it has nothing to do with the Point Pole Calculation
! within old versions of the model.

!**   Interface.
!     ----------
!       *CALL* *FGPHD(...)

!        Explicit arguments :  KFIELDS -number of fields
!        --------------------  
!                              KM - zonal wavenumber
!                              PFBUF - arrays to be processed

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!       See documentation

!     Externals.   DIFIMI, DIFIM0 - solution of the 2x2 block tridiagonal
!     ----------                    linear systems

!     Author.
!     -------
!        M. TOLSTYKH

!     Modifications.
!     --------------
!      Original  :  14/10/96
!      L.Isaksen  12/12/96 : RCORDIT global
!      M.Tolstykh 11/12/97 : Bug correction
!      M.Hamrud   01/11/00 : trans package+remove pole point
!      M.Tolstykh 28/11/00 :  Vert. dependency for Fourier diffusion
!      J.Padilla Barbosa15/01/01restore pole boundary condtns+bug corrections
! -----------------------------------------------------------------------

#endif


IMPLICIT NONE



INTEGER_M,INTENT(IN)    :: KFIELDS, KM,KSL,KDGL
INTEGER_M  :: KPTRDIV,KPTRU,KPTRV,KPTRSC
REAL_B,INTENT(INOUT)    :: PFBUF(2*KFIELDS,0:KDGL+1),PSP(2,0:KDGL+1)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, IISV, IJST, IKG, ILEN, &
             &ISTQF, ISTO3F,  ISTSVF, ISTTF,  &
             &JFLD, JGL, JJ, JK, JVAR


!     ------------------------------------------------------------------

!*   Initializations


!   Latitudinal length of computations

ILEN = KDGL + 3 - 2*KSL


!   First latitude of computations

IJST = KSL-1

!   Pointers for variables

IF(NPSP == 1) THEN
  ISTSVF = KPTRSC+2
ELSE
  ISTSVF = KPTRSC
ENDIF
ISTTF = ISTSVF + 2*NFLEVL*NFPASS
ISTQF = ISTTF + 2*NFLEVL
ISTO3F = ISTQF + 2*NFLEVL


!   Obtain velocities

DO JGL = KSL, KDGL-KSL+1
  DO JFLD = KPTRU, KPTRU+4*NFLEVL-1
    PFBUF(JFLD,JGL) = PFBUF(JFLD,JGL) *  RACTHE(JGL)
  ENDDO
ENDDO
DO JGL = 1, KSL-1
  IGLS = KDGL + 1 - JGL
  DO JFLD = 1, 2*KFIELDS
    PFBUF(JFLD,JGL)  = _ZERO_
    PFBUF(JFLD,IGLS) = _ZERO_
  ENDDO
ENDDO
IF (KM > 0) THEN

!*   Case KM # 0

  DO JFLD = 1, 2*KFIELDS
    PFBUF(JFLD,0) = _ZERO_
    PFBUF(JFLD,KDGL+1) = _ZERO_
  ENDDO
  IF (KM == 1) THEN

!    Polar extrapolation for V

    DO JFLD = KPTRV, KPTRSC-1
      PFBUF(JFLD,0) = RPWEN1*PFBUF(JFLD,1)+ RPWEN2*PFBUF(JFLD,2)
      PFBUF(JFLD,KDGL+1) = RPWES1*PFBUF(JFLD,KDGL)&
       &+ RPWES2*PFBUF(JFLD,KDGL-1)
    ENDDO

!    Assignment for U (0 -> North Pole, KDGL+1 -> South Pole)

    DO JFLD = KPTRU, KPTRV-2,2
      PFBUF(JFLD,0) = PFBUF(JFLD+2*NFLEVL+1,0)
      PFBUF(JFLD+1,0) = -PFBUF(JFLD+2*NFLEVL,0)
      PFBUF(JFLD,KDGL+1) = -PFBUF(JFLD+2*NFLEVL+1,KDGL+1)
      PFBUF(JFLD+1,KDGL+1) = PFBUF(JFLD+2*NFLEVL,KDGL+1)
    ENDDO
  ENDIF

!       IF (LVOR.AND.HDFRVOR.GT.1.) THEN
!         CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDVR
!    &     ,RSCR,RFDAL(1,1,0,KM),PFBUF(1,0))
!       ENDIF
  CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDDV &
   &,RSCR(IJST),RFDAL(1,1,0,KM),PFBUF(KPTRDIV,0))
  IF (HDFRVOR > _ONE_) THEN
    CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDVR &
     &,RSCRV(IJST),RFVAL(1,1,0,KM),PFBUF(KPTRU,0))
    CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDVR &
     &,RSCRV(IJST),RFVAL(1,1,0,KM),PFBUF(KPTRV,0))
  ENDIF
  IF (NFPASS > 0.AND.HDFRSV > _ONE_) THEN
    DO JVAR = 1, NFPASS
      IISV = (JVAR-1)*NFLEVL*2 + ISTSVF
      CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDSV &
       &,RSCRS(IJST),RFSAL(1,1,0,KM),PFBUF(IISV,0))
    ENDDO
  ENDIF
  IF (NFTHER > 0) THEN
    IF (HDFRT > _ONE_) THEN
      DO JK = 1, NFLEVL
        IKG=NPTRLL(MYSETV)-1+JK
        DO JJ = IJST, KDGL+1-IJST
          PFBUF(ISTTF+2*JK-2,JJ) = PFBUF(ISTTF+2*JK-2,JJ)&
           &- RCORDIT(IKG)*PSP(1,JJ)
          PFBUF(ISTTF+2*JK-1,JJ) = PFBUF(ISTTF+2*JK-1,JJ)&
           &- RCORDIT(IKG)*PSP(2,JJ)
        ENDDO
      ENDDO
      CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDT &
       &,RSCRT(IJST),RFTAL(1,1,0,KM),PFBUF(ISTTF,0))
      DO JK = 1, NFLEVL
        IKG=NPTRLL(MYSETV)-1+JK
        DO JJ = IJST, KDGL+1-IJST
          PFBUF(ISTTF+2*JK-2,JJ) = PFBUF(ISTTF+2*JK-2,JJ)&
           &+ RCORDIT(IKG)*PSP(1,JJ)
          PFBUF(ISTTF+2*JK-1,JJ) = PFBUF(ISTTF+2*JK-1,JJ)&
           &+ RCORDIT(IKG)*PSP(2,JJ)
        ENDDO
      ENDDO
    ENDIF
    IF (LSPQ.AND.HDFRQ > _ONE_) THEN
      CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDQ &
       &,RSCRQ(IJST),RFQAL(1,1,0,KM),PFBUF(ISTQF,0))
    ENDIF
    IF (LSPO3.AND.HDFRO3 > _ONE_) THEN
      CALL DIFIMI(IJST,KDGL+1,ILEN,NFLEVL,KFIELDS,RFHDO3 &
       &,RSCRO3(IJST),RFO3AL(1,1,0,KM),PFBUF(ISTO3F,0))
    ENDIF
  ENDIF
!       IF (HDFRSP.GT.1.) THEN
!         CALL DIFIMI(IJST,KDGL+1,ILEN,1,KFIELDS,RFHDSP
!    &     ,RSCR(IJST),RFDAL(1,1,0,KM),PSP(1,0))
!       ENDIF
ELSE

!   Case KM=0

  DO JFLD = KPTRU, KPTRSC-1, 2
    PFBUF(JFLD,0) = _ZERO_
    PFBUF(JFLD,KDGL+1) = _ZERO_
  ENDDO
  DO JFLD = 1, KPTRU-1, 2
    PFBUF(JFLD,0) = RPWEN1*PFBUF(JFLD,1) + RPWEN2*PFBUF(JFLD,2)
    PFBUF(JFLD,KDGL+1) = RPWES1*PFBUF(JFLD,KDGL)&
     &+ RPWES2*PFBUF(JFLD,KDGL-1)
  ENDDO
  DO JFLD = KPTRSC, 2*KFIELDS, 2
    PFBUF(JFLD,0) = RPWEN1*PFBUF(JFLD,1) + RPWEN2*PFBUF(JFLD,2)
    PFBUF(JFLD,KDGL+1) = RPWES1*PFBUF(JFLD,KDGL)&
     &+ RPWES2*PFBUF(JFLD,KDGL-1)
  ENDDO

!       IF (LVOR.AND.HDFRVOR.GT.1.) THEN
!         CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKDMN,RFHDVR
!    &     ,RSCR,RFDAL(1,1,0,0),PFBUF)
!       ENDIF
  CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKDMN,RFHDDV &
   &,RSCR,RFDAL(1,1,0,0),PFBUF(KPTRDIV,0))
  IF (HDFRVOR > _ONE_) THEN
    CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKVMN,RFHDVR &
     &,RSCRV,RFVAL(1,1,0,0),PFBUF(KPTRU,0))
    CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKVMN,RFHDVR &
     &,RSCRV,RFVAL(1,1,0,0),PFBUF(KPTRV,0))
  ENDIF
  IF (NFPASS > 0.AND.HDFRSV > _ONE_) THEN
    DO JVAR = 1, NFPASS
      IISV = (JVAR-1)*NFLEVL*2 + ISTSVF
      CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKSMN,RFHDSV &
       &,RSCRS,RFSAL(1,1,0,0),PFBUF(IISV,0))
    ENDDO
  ENDIF
  IF (NFTHER > 0) THEN
    IF (HDFRT > _ONE_) THEN
      DO JK = 1, NFLEVL
        IKG=NPTRLL(MYSETV)-1+JK
        DO JJ = 0 , KDGL+1
          PFBUF(ISTTF+2*JK-2,JJ) = PFBUF(ISTTF+2*JK-2,JJ)&
           &- RCORDIT(IKG)*PSP(1,JJ)
        ENDDO
      ENDDO
      CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKTMN,RFHDT &
       &,RSCRT,RFTAL(1,1,0,0),PFBUF(ISTTF,0))
      DO JK = 1, NFLEVL
        DO JJ = 0 , KDGL+1
          IKG=NPTRLL(MYSETV)-1+JK
          PFBUF(ISTTF+2*JK-2,JJ) = PFBUF(ISTTF+2*JK-2,JJ)&
           &+ RCORDIT(IKG)*PSP(1,JJ)
        ENDDO
      ENDDO
    ENDIF
    IF (LSPQ.AND.HDFRQ > _ONE_) THEN
      CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKQMN,RFHDQ &
       &,RSCRQ,RFQAL(1,1,0,0),PFBUF(ISTQF,0))
    ENDIF
    IF (LSPO3.AND.HDFRO3 > _ONE_) THEN
      CALL DIFIM0(KDGL+1,NFLEVL,KFIELDS,RKO3MN,RFHDO3 &
       &,RSCRO3,RFO3AL(1,1,0,0),PFBUF(ISTO3F,0))
    ENDIF
  ENDIF
!       IF (HDFRSP.GT.1.) THEN
!         CALL DIFIM0(KDGL+1,1,KFIELDS,RKDMN,RFHDSP
!    &     ,RSCR,RFDAL(1,1,0,0),PFBUF(1,0))
!       ENDIF
ENDIF

DO JGL = KSL, KDGL-KSL+1
  DO JFLD = KPTRU, KPTRU+4*NFLEVL-1
    PFBUF(JFLD,JGL) = PFBUF(JFLD,JGL) /  RACTHE(JGL)
  ENDDO
ENDDO

! -----------------------------------------------------------------

RETURN
END SUBROUTINE FGPHD
