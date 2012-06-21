SUBROUTINE EUVVD(KTAG,KM,KMLOC,KFLEV,PUV,KU,KV,KDIMUV,PVORDIV,KVOR,KDIV,KDIMVORDIV,PUB,PVB,LDB)

!**** *EUVVD* - VOR and DIV computation in spectral space from
!                U AND V. The computation is done in two steps :
!                y-derivatives and x-derivatives
!                (and saving the mean of u and v components)
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVVD(KM,KFLEV,PU,PV,PVOR,PDIV)

!        Explicit arguments :  KTAG  : Tag for distribution of mean wind
!        -------------------   KM    : Global wavenumber treated
!                              KMLOC : Local wavenumber treated
!                              KFLEV : Number of levels
!                              PU    : Spectral wind - U component
!                              PV    : Spectral wind - V component
!                              PVOR  : Spectral vorticity
!                              PDIV  : Spectral divergence
!                              PUB   : Mean wind - U component
!                              PVB   : Mean wind - V component
!                              LDB   : .TRUE. to compute and distribute mean wind


!     Method.
!     -------

!     Externals.
!     ----------
!                MPE_SEND, MPE_RECV - Message passing communications
!                ABOR1

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-03
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     R. El Khatib : 98-01-27 Tag
!     R. El Khatib : 98-04-01 mean wind as argument of subroutine and
!                             mandatory computation
!     L. Gerard    : 98-12-04: NPRTRW, MYSETW
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NUMP
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LMESSP   ,NPRINTLEV
USE YEMGEO   , ONLY : EXWN     ,EYWN
USE YEMLAP   , ONLY : NCPL2M
USE YOMMP    , ONLY : NPRCIDS  ,MYSETW   ,NPROCM
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


LOGICAL, INTENT(IN) :: LDB
INTEGER_M, INTENT(IN) :: KTAG, KM, KMLOC, KFLEV
INTEGER_M, INTENT(IN) :: KU,KV,KDIMUV,KVOR,KDIV,KDIMVORDIV
REAL_B, INTENT(IN)  :: PUV  (KDIMUV,NDGLSUR)
REAL_B, INTENT(OUT) :: PVORDIV(KDIMVORDIV,NDGLSUR)
REAL_B, INTENT(OUT) :: PUB(KFLEV), PVB(KFLEV)

REAL_B :: ZSPU(2*KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IJI, IJR, ILEN, IN, IPROCM0, IR, ISENDER,&
             &ISND, ITAG, ITAGR, JA, JF, JGL, JL

!     LOCAL REAL SCALARS
REAL_B :: ZIM, ZIN



!     1. COMPUTE DU/DX AND DV/DX
!        -----------------------

ZIM=REAL(KM,JPRB)*EXWN
DO JF=1,KFLEV
  IJR=2*(JF-1)+1
  IJI=IJR+1
  DO JL=1,NDGLG
    PVORDIV(KDIV+IJR-1,JL)=-ZIM*PUV(KU+IJI-1,JL)
    PVORDIV(KDIV+IJI-1,JL)= ZIM*PUV(KU+IJR-1,JL)
    PVORDIV(KVOR+IJR-1,JL)=-ZIM*PUV(KV+IJI-1,JL)
    PVORDIV(KVOR+IJI-1,JL)= ZIM*PUV(KV+IJR-1,JL)
  ENDDO
ENDDO

!*    2. COMPUTE VOR AND DIV
!        -------------------

DO JGL=1,NCPL2M(KM),2
  IN=(JGL-1)/2
  ZIN=REAL(IN,JPRB)*EYWN
  DO JF=1,2*KFLEV
    PVORDIV(KVOR+JF-1,JGL) = PVORDIV(KVOR+JF-1,JGL) + ZIN*PUV(KU+JF-1,JGL+1)
    PVORDIV(KVOR+JF-1,JGL+1) = PVORDIV(KVOR+JF-1,JGL+1) - ZIN*PUV(KU+JF-1,JGL)
    PVORDIV(KDIV+JF-1,JGL) = PVORDIV(KDIV+JF-1,JGL) - ZIN*PUV(KV+JF-1,JGL+1)
    PVORDIV(KDIV+JF-1,JGL+1) = PVORDIV(KDIV+JF-1,JGL+1) + ZIN*PUV(KV+JF-1,JGL)
  ENDDO
ENDDO

!*    3. PE TREATING KM=0 SEND MEAN WIND ; OTHERS RECIEVE ONCE
!        -----------------------------------------------------

IF (LDB) THEN

  IF (KM == 0) THEN
    DO JL=1,KFLEV
      IR=2*JL-1
      PUB(JL) = PUV(KU+IR-1,1)
      PVB(JL) = PUV(KV+IR-1,1)
    ENDDO
  ENDIF

  IF (LMESSP.AND.NPRTRW > 1.AND.KFLEV > 0) THEN

    IF (KM == 0) THEN
      ZSPU(1:KFLEV)=PUB(1:KFLEV)
      ZSPU(KFLEV+1:2*KFLEV)=PVB(1:KFLEV)
      DO JA=1,NPRTRW
        IF (JA /= MYSETW) THEN
          ISND = JA
          ITAG=300000+KTAG*NPROC+JA
          CALL MPE_SEND(ZSPU,2*KFLEV,MREALT,NPRCIDS(ISND),ITAG,0,0,0,IERR)
          IF (IERR < 0) THEN
            CALL ABOR1('SEND SPU : ERROR IN MPE_SEND')
          ELSEIF(NPRINTLEV == 2) THEN
            WRITE(NULOUT,*) 'SEND SPU : send spectral field',&
             &' to ',NPRCIDS(ISND),' with tag ',ITAG
          ENDIF
        ENDIF
      ENDDO
    ELSE
      IF (KMLOC == 1) THEN
        IPROCM0=NPROCM(0)
        IF (IPROCM0 /= MYSETW) THEN
          ITAG=300000+KTAG*NPROC+MYSETW
          ISND=IPROCM0
          CALL MPE_RECV(ZSPU,2*KFLEV,MREALT,NPRCIDS(ISND),ITAG,&
           &0,0,0,ILEN,ISENDER,ITAGR,IERR)
          IF (IERR < 0) THEN
            CALL ABOR1('RECV SPU : ERROR IN MPE_RECV')
          ELSEIF(NPRINTLEV == 2) THEN
            WRITE(NULOUT,*) 'RECV SPU : recv spectral field',&
             &' from ',ISENDER,' with tag ',ITAGR
          ENDIF
          IF (ILEN /= 2*KFLEV) THEN
            CALL ABOR1('RECV SPU: INVALID RECEIVE MESSAGE LENGHT')
          ENDIF
          PUB(1:KFLEV)=ZSPU(1:KFLEV)
          PVB(1:KFLEV)=ZSPU(KFLEV+1:2*KFLEV)
        ENDIF
      ENDIF
    ENDIF

  ENDIF

ENDIF

RETURN
END SUBROUTINE EUVVD
