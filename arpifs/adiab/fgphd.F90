SUBROUTINE FGPHD(KFIELD,KFLD2,KM,PFBUF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NFLEVL   ,&
            &NFTHER   ,NFPASS   ,LVOR     ,LSPQ    ,LSPO3
USE YOMDYN   , ONLY : RCORDIT  ,HDFRVOR  ,HDFRT    ,HDFRQ    ,&
           &HDFRO3   ,HDFRSV   
USE YOMGEM   , ONLY : NDGLU
USE YOMLEG   , ONLY : RACTHE
USE YOMMP    , ONLY : MYSETV   ,NPTRLL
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
!            Fourier space horizontal diffusion

!**   Interface.
!     ----------
!       *CALL* *FGPHD(...)

!        Explicit arguments :  KFIELD -number of fields
!        --------------------  KFLD2 - maximum number of fields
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
!        Original  :  14/10/96
!        L.Isaksen  12/12/96 : RCORDIT global
!        M.Tolstykh 11/12/97 : Bug correction

! -----------------------------------------------------------------------

#endif


IMPLICIT NONE



INTEGER_M,INTENT(IN)    :: KFIELD, KFLD2, KM
REAL_B,INTENT(INOUT)    :: PFBUF(0:NDGLG+1,2*KFLD2)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, IISV, IJST, IKG, ILEN, ILNMX, ISL,&
             &ISTDF, ISTQF, ISTO3F, ISTSPF, ISTSVF, ISTTF, ISTUF, &
             &ISTVF, JFLD, JGL, JJ, JK, JVAR


!     ------------------------------------------------------------------

!*   Initializations

ISL = NDGNH-NDGLU(KM)+1
ISL = MAX(ISL,1)

!   Latitudinal length of computations

ILEN = NDGLG + 3 - 2*ISL

!   First dimension of PFBUF

ILNMX = NDGLG + 1

!   First latitude of computations

IJST = ISL - 1

!   Pointers for variables

IF (LVOR) THEN
  ISTDF = 2*NFLEVL+1
  ISTUF = 4*NFLEVL+1
  ISTVF = 6*NFLEVL+1
  ISTSPF= 8*NFLEVL+1
ELSE
  ISTDF = 1
  ISTUF = 2*NFLEVL+1
  ISTVF = 4*NFLEVL+1
  ISTSPF= 6*NFLEVL+1
ENDIF
ISTTF = ISTSPF + 2*NFLEVL*NFPASS+2
ISTQF = ISTTF + 2*NFLEVL
ISTO3F = ISTQF + 2*NFLEVL
ISTSVF = ISTSPF + 2

!   Obtain velocities

DO JGL = ISL, NDGNH
  IGLS = NDGLG+1-JGL
  DO JFLD = ISTUF, ISTSPF-1
    PFBUF(JGL,JFLD) = PFBUF(JGL,JFLD) *  RACTHE(JGL)
    PFBUF(IGLS,JFLD) = PFBUF(IGLS,JFLD) * RACTHE(IGLS)
  ENDDO
ENDDO
DO JGL = 1, ISL-1
  IGLS = NDGLG + 1 - JGL
  DO JFLD = 1, 2*KFIELD
    PFBUF(JGL,JFLD) = _ZERO_
    PFBUF(IGLS,JFLD) = _ZERO_
  ENDDO
ENDDO
IF (KM > 0) THEN

!*   Case KM # 0

  DO JFLD = 1, 2*KFIELD
    PFBUF(0,JFLD) = _ZERO_
    PFBUF(NDGLG+1,JFLD) = _ZERO_
  ENDDO
  IF (KM == 1) THEN

!    Polar extrapolation for V

    DO JFLD = ISTUF+2*NFLEVL, ISTSPF-1
      PFBUF(0,JFLD) = RPWEN1*PFBUF(1,JFLD)+ RPWEN2*PFBUF(2,JFLD)
      PFBUF(NDGLG+1,JFLD) = RPWES1*PFBUF(NDGLG,JFLD)&
       &+ RPWES2*PFBUF(NDGLG-1,JFLD)
    ENDDO

!    Assignment for U (0 -> N.P., NDGLG+1 -> S.P.)

    DO JFLD = ISTUF, ISTUF+2*NFLEVL-2,2
      PFBUF(0,JFLD) = PFBUF(0,JFLD+2*NFLEVL+1)
      PFBUF(0,JFLD+1) = -PFBUF(0,JFLD+2*NFLEVL)
      PFBUF(NDGLG+1,JFLD) = -PFBUF(NDGLG+1,JFLD+2*NFLEVL+1)
      PFBUF(NDGLG+1,JFLD+1) = PFBUF(NDGLG+1,JFLD+2*NFLEVL)
    ENDDO
  ENDIF
!       IF (LVOR.AND.HDFRVOR.GT.1.) THEN
!         CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDVR
!    &     ,RSCR,RFDAL(1,0,KM),PFBUF(0,1))
!       ENDIF
  CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDDV &
   &,RSCR(IJST),RFDAL(1,0,KM),PFBUF(0,ISTDF))
  IF (HDFRVOR > _ONE_) THEN
    CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDVR &
     &,RSCRV(IJST),RFVAL(1,0,KM),PFBUF(0,ISTUF))
    CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDVR &
     &,RSCRV(IJST),RFVAL(1,0,KM),PFBUF(0,ISTVF))
  ENDIF
  IF (NFPASS > 0.AND.HDFRSV > _ONE_) THEN
    DO JVAR = 1, NFPASS
      IISV = (JVAR-1)*NFLEVL*2 + ISTSVF
      CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDSV &
       &,RSCRS(IJST),RFSAL(1,0,KM),PFBUF(0,IISV))
    ENDDO
  ENDIF
  IF (NFTHER > 0) THEN
    IF (HDFRT > _ONE_) THEN
      DO JK = 1, NFLEVL
        IKG=NPTRLL(MYSETV)-1+JK
        DO JJ = IJST, NDGLG+1-IJST
          PFBUF(JJ,ISTTF+2*JK-2) = PFBUF(JJ,ISTTF+2*JK-2)&
           &- RCORDIT(IKG)*PFBUF(JJ,ISTSPF)
          PFBUF(JJ,ISTTF+2*JK-1) = PFBUF(JJ,ISTTF+2*JK-1)&
           &- RCORDIT(IKG)*PFBUF(JJ,ISTSPF+1)
        ENDDO
      ENDDO
      CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDT &
       &,RSCRT(IJST),RFTAL(1,0,KM),PFBUF(0,ISTTF))
      DO JK = 1, NFLEVL
        IKG=NPTRLL(MYSETV)-1+JK
        DO JJ = IJST, NDGLG+1-IJST
          PFBUF(JJ,ISTTF+2*JK-2) = PFBUF(JJ,ISTTF+2*JK-2)&
           &+ RCORDIT(IKG)*PFBUF(JJ,ISTSPF)
          PFBUF(JJ,ISTTF+2*JK-1) = PFBUF(JJ,ISTTF+2*JK-1)&
           &+ RCORDIT(IKG)*PFBUF(JJ,ISTSPF+1)
        ENDDO
      ENDDO
    ENDIF
    IF (LSPQ.AND.HDFRQ > _ONE_) THEN
      CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDQ &
       &,RSCRQ(IJST),RFQAL(1,0,KM),PFBUF(0,ISTQF))
    ENDIF
    IF (LSPO3.AND.HDFRO3 > _ONE_) THEN
      CALL DIFIMI(IJST,ILNMX,ILEN,NFLEVL,RFHDO3 &
       &,RSCRO3(IJST),RFO3AL(1,0,KM),PFBUF(0,ISTO3F))
    ENDIF
  ENDIF
!       IF (HDFRSP.GT.1.) THEN
!         CALL DIFIMI(IJST,ILNMX,ILEN,1,RFHDSP
!    &     ,RSCR(IJST),RFDAL(1,0,KM),PFBUF(0,ISTSPF))
!       ENDIF
ELSE

!   Case KM=0

  DO JFLD = ISTUF, ISTSPF-1, 2
    PFBUF(0,JFLD) = _ZERO_
    PFBUF(NDGLG+1,JFLD) = _ZERO_
  ENDDO
  DO JFLD = 1, ISTUF-1, 2
    PFBUF(0,JFLD) = RPWEN1*PFBUF(1,JFLD) + RPWEN2*PFBUF(2,JFLD)
    PFBUF(NDGLG+1,JFLD) = RPWES1*PFBUF(NDGLG,JFLD)&
     &+ RPWES2*PFBUF(NDGLG-1,JFLD)
  ENDDO
  DO JFLD = ISTSPF, 2*KFIELD, 2
    PFBUF(0,JFLD) = RPWEN1*PFBUF(1,JFLD) + RPWEN2*PFBUF(2,JFLD)
    PFBUF(NDGLG+1,JFLD) = RPWES1*PFBUF(NDGLG,JFLD)&
     &+ RPWES2*PFBUF(NDGLG-1,JFLD)
  ENDDO
!       IF (LVOR.AND.HDFRVOR.GT.1.) THEN
!         CALL DIFIM0(NDGLG+1,NFLEVL,RKDMN,RFHDVR
!    &     ,RSCR,RFDAL(1,0,0),PFBUF)
!       ENDIF
  CALL DIFIM0(NDGLG+1,NFLEVL,RKDMN,RFHDDV,RSCR,RFDAL(1,0,0),PFBUF(0,ISTDF))
  IF (HDFRVOR > _ONE_) THEN
    CALL DIFIM0(NDGLG+1,NFLEVL,RKVMN,RFHDVR &
     &,RSCRV,RFVAL(1,0,0),PFBUF(0,ISTUF))
    CALL DIFIM0(NDGLG+1,NFLEVL,RKVMN,RFHDVR &
     &,RSCRV,RFVAL(1,0,0),PFBUF(0,ISTVF))
  ENDIF
  IF (NFPASS > 0.AND.HDFRSV > _ONE_) THEN
    DO JVAR = 1, NFPASS
      IISV = (JVAR-1)*NFLEVL*2 + ISTSVF
      CALL DIFIM0(NDGLG+1,NFLEVL,RKSMN,RFHDSV &
       &,RSCRS,RFSAL(1,0,0),PFBUF(0,IISV))
    ENDDO
  ENDIF
  IF (NFTHER > 0) THEN
    IF (HDFRT > _ONE_) THEN
      DO JK = 1, NFLEVL
        IKG=NPTRLL(MYSETV)-1+JK
        DO JJ = 0 , NDGLG+1
          PFBUF(JJ,ISTTF+2*JK-2) = PFBUF(JJ,ISTTF+2*JK-2)&
           &- RCORDIT(IKG)*PFBUF(JJ,ISTSPF)
        ENDDO
      ENDDO
      CALL DIFIM0(NDGLG+1,NFLEVL,RKTMN,RFHDT &
       &,RSCRT,RFTAL(1,0,0),PFBUF(0,ISTTF))
      DO JK = 1, NFLEVL
        DO JJ = 0 , NDGLG+1
          IKG=NPTRLL(MYSETV)-1+JK
          PFBUF(JJ,ISTTF+2*JK-2) = PFBUF(JJ,ISTTF+2*JK-2)&
           &+ RCORDIT(IKG)*PFBUF(JJ,ISTSPF)
        ENDDO
      ENDDO
    ENDIF
    IF (LSPQ.AND.HDFRQ > _ONE_) THEN
      CALL DIFIM0(NDGLG+1,NFLEVL,RKQMN,RFHDQ &
       &,RSCRQ,RFQAL(1,0,0),PFBUF(0,ISTQF))
    ENDIF
    IF (LSPO3.AND.HDFRO3 > _ONE_) THEN
      CALL DIFIM0(NDGLG+1,NFLEVL,RKO3MN,RFHDO3 &
       &,RSCRO3,RFO3AL(1,0,0),PFBUF(0,ISTO3F))
    ENDIF
  ENDIF
!       IF (HDFRSP.GT.1.) THEN
!         CALL DIFIM0(NDGLG+1,1,RKDMN,RFHDSP
!    &     ,RSCR,RFDAL(1,0,0),PFBUF(0,ISTSPF))
!       ENDIF
ENDIF
DO JGL = ISL, NDGNH
  IGLS = NDGLG + 1 - JGL
  DO JFLD = ISTUF, ISTSPF-1
    PFBUF(JGL,JFLD) = PFBUF(JGL,JFLD) /  RACTHE(JGL)
    PFBUF(IGLS,JFLD) = PFBUF(IGLS,JFLD) / RACTHE(IGLS)
  ENDDO
ENDDO

! -----------------------------------------------------------------

RETURN
END SUBROUTINE FGPHD
