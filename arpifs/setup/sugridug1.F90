SUBROUTINE SUGRIDUG1

!**** *SUGRIDUG1*  - Initialize the upper air grid-point fields using
!                    artificial data

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           using artificial data

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUG1

!        Explicit arguments :
!        ------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-09-22 
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument .FALSE. in 'CALL SPEREE'.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,&
            &NPROMA   ,NSMAX    ,NSPEC2   ,NUMP

USE YOMLUN   , ONLY : NULOUT
USE YOMCT3   , ONLY : LGPQINSP
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC     ,YQ
USE YOMLAP   , ONLY : NASM0    ,MYMS


IMPLICIT NONE


! * LOCAL REAL ARRAYS:
REAL_B,ALLOCATABLE :: ZZQT0(:,:)
REAL_B,ALLOCATABLE :: ZSPQ(:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ICEND, IENDC, IM, IPCT, IPT, ISP, ISTC, J, JLEV, JMLOC, JN, JSTGLO &
             & , JLON, JROF, IBL, IFLD, JGL ,JGFL

! * LOCAL LOGICAL SCALARS:

LOGICAL :: LLINIT0
LOGICAL :: LLFILLED

! * LOCAL REAL SCALARS:
REAL_B :: ZQMAX, ZQMIN


!     ------------------------------------------------------------------


LLINIT0=.TRUE.
IPT=0
! Set Gridpoint part of GFL to ZERO
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    GFL(:,:,JGFL,:) =_ZERO_
  ENDIF
ENDDO

IF( YQ%LGP )THEN
  ALLOCATE (ZZQT0(NGPTOT,NFLEVG))
  ALLOCATE (ZSPQ(NSPEC2))
  ZSPQ(:)=_ZERO_
  ZZQT0(:,:)=_ZERO_
  ZQMIN= 0.25E-5_JPRB
  ZQMAX= 0.01_JPRB
  DO JLEV=1,NFLEVG
    DO JMLOC=1,NUMP
      IM = MYMS(JMLOC)
      DO JN=IM,NSMAX
        ISP = NASM0(IM)+(JN-IM)*2
        ZSPQ(ISP)=1.E-09_JPRB * IM * JN * JLEV &
         &/ ( REAL(NSMAX*NSMAX,JPRB) * REAL(NFLEVG,JPRB) )
        IF (IM  /=  0) THEN
          ZSPQ(ISP+1)=_ZERO_
        ENDIF
      ENDDO
    ENDDO
    IF (NUMP > 0.AND. MYMS(1) == 0) THEN
      ZSPQ(NASM0(0))=ZQMIN+ (ZQMAX-ZQMIN)*&
       &MAX(_ZERO_,REAL(2*JLEV,JPRB)/REAL(NFLEVG,JPRB)-_ONE_)
    ENDIF
    CALL SPEREE(1,1,ZSPQ,ZZQT0(1,JLEV))
  ENDDO
  DEALLOCATE(ZSPQ)
ENDIF

!     ------------------------------------------------------------------

!*       ADD TO UPPER AIR GRIDPOINT WORKFILE.
!        ------------------------------------


IF(YQ%LGP) THEN
  DO JSTGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    IPCT=1
    ISTC=1
    IENDC=ICEND
    IBL=(JSTGLO-1)/NPROMA+1
    IFLD=0
    DO JLEV=1,NFLEVG
      DO J=ISTC,IENDC
        GFL(J,JLEV,YQ%MP,IBL)= ZZQT0(JSTGLO+J-1,JLEV)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (ALLOCATED(ZZQT0)) DEALLOCATE (ZZQT0)

WRITE(NULOUT,'(A,A)') ' SUGRIDUG1 : STATISTICS FOR ALL ','GFL FIELDS'
DO JGFL=1,YGFL%NUMFLDS
  WRITE(NULOUT,'(A)') YGFLC(JGFL)%CNAME
  CALL GPNORM3 (GFL,YGFL%NDIM,JGFL)
ENDDO


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGRIDUG1
