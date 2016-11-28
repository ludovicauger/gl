SUBROUTINE HPOS_DYN(YDGEOMETRY,KEND,KSTGLO,YDGSGEOM,PARFP1,PFPBUF1,PAUX)

!**** *HPOS_DYN*  - HORIZONTAL POST-PROCESSING

!     PURPOSE.
!     --------
!        FILL THE "SEMI-LAGRANGIAN" BUFFERS WITH THE FIELDS TO TRANSFER
!        OR INTERPOLATE

!**   INTERFACE.
!     ----------
!       *CALL* *HPOS_DYN*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT:
!          KEND       : last adress in in horizontal dimension
!          KSTGLO     : global offset (used in message passing version)
!          YDGSGEOM   : Grid point geometry

!         INPUT/OUTPUT:
!          PFPBUF1    : interpolation buffer containing the fields to interpolate

!         OUTPUT:
!          PARFP1     : parity for interpolation buffer PFPBUF1 1=scalar; -1=vector.

!        IMPLICIT ARGUMENTS
!        --------------------
!        se #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        ORIGINAL : 16-Sep-2016 from HPOS

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPGT0B  ,NFPAUXB
USE YOMAFN   , ONLY : TFP_DYNDS,TFP_SP   ,TFP_ABS
USE YOMFPC   , ONLY : LFPLOSP
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN 
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMOMPDIST,ONLY : GPP
USE YOMGSGEOM, ONLY : TGSGEOM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAUX(YDGEOMETRY%YRDIM%NPROMA,NFPAUXB)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PARFP1(NFPBFIN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPBUF1(YDGEOMETRY%YRDIM%NPROMA,NFPBFIN) 

REAL(KIND=JPRB) :: ZRCORI(YDGEOMETRY%YRDIM%NPROMA), ZGM(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: IORDER(NFPBFIN)
INTEGER(KIND=JPIM) :: INC, IFLD, IST, IJ, IOFF, II, IBL, J, JFLD, JI

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fptensor.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HPOS_DYN',0,ZHOOK_HANDLE)

ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA)
!     ------------------------------------------------------------------

!*       1. PRELIMINARY INITIALISATIONS.
!           ----------------------------

!     IST     : first adress in post-processing buffers to read

IBL=(KSTGLO-1)/NPROMA+1

IST=1

ZGM(IST:KEND)=YDGSGEOM%GM(IST:KEND)

!     ------------------------------------------------------------------

!*       3. DYNAMICS
!           --------

IF (.NOT.ALLOCATED(GPP)) CALL ABOR1('HPOS_DYN : GPP NOT ALLOCATED')
IF (NFPGT0B /= SIZE(GPP,2)) CALL ABOR1('HPOS_DYN : GPP WRONG SECOND DIMENSION')

IOFF=0
DO J=1, NFPOSDYN
  IJ=NFPTRDYN(J)
  INC=SUM(QFPTYPE%ISPD(1:QFPTYPE%ILEV(IJ),IJ))
  DO IFLD=1,INC
    JFLD=IFLD+IOFF
    IF (QFPTYPE%ISF(IJ) >= 1) THEN
    ! Spectrally fitted data
      II=QFPTYPE%IGT1(IJ,0)+IFLD-1
      DO JI=IST,KEND
        PFPBUF1(JI,JFLD)=GPP(JI,II,IBL)
      ENDDO
    ELSE
    ! Non-spectrally fitted data
      II=QFPTYPE%IGPX(IJ)+IFLD-1
      DO JI=IST,KEND
        PFPBUF1(JI,JFLD)=PAUX(JI,II)
      ENDDO
    ENDIF
  ENDDO
  IOFF=IOFF+INC
ENDDO

IF (LFPOSHOR) THEN
  ! Tensors aspects :
  IOFF=0
  DO J=1, NFPOSDYN
    IJ=NFPTRDYN(J)
    INC=SUM(QFPTYPE%ISPD(1:QFPTYPE%ILEV(IJ),IJ))
    DO IFLD=1,INC
      JFLD=IFLD+IOFF
      IORDER(JFLD)=ABS(TFP_DYNDS(IJ)%IORDR)
    ENDDO
    IOFF=IOFF+INC
  ENDDO
  CALL FPTENSOR(IST,KEND,NPROMA,NFPBFIN,IORDER,ZGM,PFPBUF1,PARFP1)
ELSE
  ! For security
  PARFP1(:)=HUGE(1._JPRB)
ENDIF

! Particular cases :
IOFF=0
DO J=1, NFPOSDYN
  IJ=NFPTRDYN(J)
  INC=SUM(QFPTYPE%ISPD(1:QFPTYPE%ILEV(IJ),IJ))
  DO IFLD=1,INC
    JFLD=IFLD+IOFF
    IF (IJ==TFP_ABS%ICOD .AND. LFPOSHOR) THEN
      ! Absolute vorticity => add Coriolis parameter
      DO JI=IST,KEND
        PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)+YDGSGEOM%RCORI(JI)
      ENDDO
    ELSEIF (IJ==TFP_ABS%ICOD .AND. .NOT.LFPOSHOR) THEN
      ! (Reduced) Absolute vorticity => add (Reduced) Coriolis parameter
      DO JI=IST,KEND
        PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)+YDGSGEOM%RCORI(JI)/(ZGM(JI)**2)
      ENDDO
    ELSEIF (IJ==TFP_SP%ICOD .AND. LFPOSHOR .AND.(.NOT.LFPLOSP) ) THEN
      ! Ps => Ln(Ps)
      DO JI=IST,KEND
        PFPBUF1(JI,JFLD)=LOG(PFPBUF1(JI,JFLD))
      ENDDO
    ENDIF

  ENDDO
  IOFF=IOFF+INC
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HPOS_DYN',1,ZHOOK_HANDLE)
END SUBROUTINE HPOS_DYN
