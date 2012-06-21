SUBROUTINE FPCLIPHY(KFLD,KST,KEND,PROW,KFPROMA,LDCLI,PCLI,KFLDCLI)

#include "tsmbkind.h"

USE PTRFP4   , ONLY : YRQGFP
USE YOMRFPDS , ONLY : MOFPTR
USE YOMAFN   , ONLY : GFP_SDOG ,GFP_ACOT ,GFP_DPAT ,GFP_PADOU,GFP_PADOV, &
          & GFP_ST   ,GFP_DST  ,GFP_SD

#ifdef DOC

!**** *FPCLIPHY*  - FULL-POS writer of the output climatology

!     PURPOSE.
!     --------
!        To write the output climatology in the post-processing buffers
!        and initialize a logical climatology mask

!**   INTERFACE.
!     ----------
!       *CALL* *FPCLIPHY*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFLD   : number of fields in output row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFPROMA: length of the output row.
!         PCLI   : output climatology row
!         KFLDCLI: total number of fields in climatology row

!        OUTPUT:
!         LDCLI : logical mask : .TRUE. if the climatology
!                  field has been written
!         PROW   : output fields row

!        IMPLICIT ARGUMENTS
!        --------------------
!          See module above

!     METHOD.
!     -------
!          Scan the request ; if it is a climatology field
!          and the corresponding climatology is at disposal, 
!          then fill the row and set the logical mask to .TRUE.

!     EXTERNALS.
!     ----------
!      None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-03 (partially from FPINTPHY)
!        R. El Khatib 00-04-05 Replace hard-coded names
!        D. Giard     00-10-25 Albedos of bare ground and vegetation
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN)  :: KFLD, KST, KEND, KFPROMA, KFLDCLI
REAL_B,    INTENT(INOUT)  :: PCLI(KFPROMA,KFLDCLI)
LOGICAL,   INTENT(OUT) :: LDCLI(KFLD)
REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFLD)


INTEGER_M :: JF, ISDOG, IACOT,IDPAT, ICOD, IPTR, JI

LOGICAL :: LL

REAL_B :: ZU(KFPROMA), ZV(KFPROMA)

!     ------------------------------------------------------------------

!*       1. Initializations
!           ---------------

ISDOG=MOFPTR(GFP_SDOG%ICOD)
IDPAT=MOFPTR(GFP_DPAT%ICOD)
IACOT=MOFPTR(GFP_ACOT%ICOD)


!*       2. Loop on fields
!           --------------

DO JF=1,KFLD

  ICOD=YRQGFP%ICOD(JF)
  IPTR=MOFPTR(ICOD)

  IF (IPTR > 0) THEN
!   Climatology exists for this field :
    IF (ICOD == GFP_ST%ICOD .OR. ICOD == GFP_DST%ICOD .OR. &
     &  ICOD == GFP_SD%ICOD) THEN
!     Actually Ts, Td, Snow depth are pronostic fields
      LDCLI(JF)=.FALSE.
    ELSE
!     Climatology exists, get it :
      DO JI=KST,KEND
        PROW(JI,JF)=PCLI(JI,IPTR)
      ENDDO
      LDCLI(JF)=.TRUE.
    ENDIF
  ELSE
!   No actual climatology for this field :
    IF (IACOT*IDPAT*ISDOG > 0 .AND. & 
     & (ICOD == GFP_PADOU%ICOD .OR. ICOD == GFP_PADOV%ICOD)) THEN
!     Climatology exists indirectly for the vector of anisotropy,
!     defined by its circular coordinates :
!     module = (sigma**2)*(1-gamma)/(1+gamma) ; angle  = 2*alpha
!     where sigma = standard deviation of orography
!     gamma = Anisotropy coefficient of topography
!     alpha = Direction of the principal axis of the topography
      LL=.TRUE.
      CALL CVLANISO(KST,KEND,KFPROMA,LL,LL,LL,PCLI(1,IACOT),PCLI(1,IDPAT),ZU, &
       & ZV,PCLI(1,ISDOG))
      IF (ICOD == GFP_PADOU%ICOD) THEN
        DO JI=KST,KEND
          PROW(JI,JF)=ZU(JI)
        ENDDO
      ELSEIF (ICOD == GFP_PADOV%ICOD) THEN
        DO JI=KST,KEND
          PROW(JI,JF)=ZV(JI)
        ENDDO
      ENDIF
      LDCLI(JF)=.TRUE.
    ELSE
!     No climatology
      LDCLI(JF)=.FALSE.
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPCLIPHY
