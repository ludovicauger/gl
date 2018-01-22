!ocl list_copy(32,YDFPSTRUCT%NSLOFF)
!ocl list_copy(32,YDFPSTRUCT%NSLEXT)
SUBROUTINE FPSCAW(YDFPWSTD,YDFPSTRUCT,KLEN,KSTART,KEND,KOFF,KL0)

!**** *FPSCAW  -  FULL-POS:
!                 Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16

!                 Once known the coordinates 
!                 (DM-local ilon, DM-local ilat) of the points numbered 
!                 13, 7, 9, 15 (respectively (MLONN,MLAT-1), (MLON,MLAT),
!                 (MLOS,MLAT+1), (MLOSS,MLAT+2)), one computes the position
!                 irof=KL0(ilen,inumlat) in the interpolation buffer
!                 dimensioned with NPROMA. KL0(.,inumlat =1,2,3,4) correspond 
!                 respectively with (MLONN,MLAT-1), (MLON,MLAT),
!                 (MLOS,MLAT+1), (MLOSS,MLAT+2), 
!                 i.e. resp. points numbered 13, 7, 9
!                 and 15 (for consistency with routine LASCAW).

!                 This routine has been written after LASCAW.
!                 SUHOW1+SUHOW2+FPSCAW for FULL-POS plays the same part as
!                 LASCAW for semi-Lagrangian or observation interpolations.

!                 Computations are DM-local if distributed memory.

!**   Interface.
!     ----------
!        *CALL* *FPSCAW(...)

!        Explicit arguments :
!        --------------------
!        All the other following quantities involved in DM computations 
!         are DM-local.

!        INPUT:
!          KLEN       - horizontal dimension
!          KSTART     - first element of arrays where computations are 
!                       performed.
!          KEND       - depth of work.
!          KOFF      - pp packet offset

!        OUTPUT:
!          KL0        - index of the four western points
!                       of the 16 points interpolation grid.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        No external.

!     Reference.
!     ----------
!        Documentation about FULL-POS.

!     Author.
!     -------
!      K. YESSAD (MARCH 1997).

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 28-Jul-2006 Porting to NEC
!      K. Yessad: 28-02-2007 DM-features optimisations in FULL-POS
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      P.Marguinaud (Oct 2014): Allow a wider halo
!      R. El Khatib 27-Jul-2016 interpolations over C+I+E
!     ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMWFPB, ONLY : TFPWSTD
USE EINT_MOD, ONLY : SL_STRUCT

!     ----------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPWSTD),  INTENT(IN) :: YDFPWSTD
TYPE(SL_STRUCT),   INTENT(IN) :: YDFPSTRUCT
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KLEN,YDFPSTRUCT%NSLWIDE+1)  ! should rather be (KLEN,JPROW*2) with JPROW=2 ?

!     ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILA0, ILA1, ILA1G, ILA2, ILA2G, ILA3, ILA3G, ILAG, ILO
INTEGER(KIND=JPIM) :: ILO1, ILO2, ILO3, JLEN,ILOC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPSCAW',0,ZHOOK_HANDLE)
ASSOCIATE(MLAT=>YDFPWSTD%MLAT, MLONN=>YDFPWSTD%MLONN, MLON=>YDFPWSTD%MLON, &
 & MLOS=>YDFPWSTD%MLOS, MLOSS=>YDFPWSTD%MLOSS)

!     ----------------------------------------------------------------------

!*       2.    COMPUTE ADRESSES
!              ----------------

IF (YDFPSTRUCT%NSLWIDE  == 0) THEN

  !      2.1  Pointer for  buffer transfer

  DO JLEN=KSTART,KEND

    ! * Block offset :
    KL0(JLEN,1)=KOFF + JLEN

  ENDDO

ELSE

  !      2.2  Pointer for 12 points interpolations and bilinear interpolation.

  DO JLEN=KSTART,KEND

    ! * Block offset :
    ILOC=KOFF + JLEN

    ! * Latitude of point 1:
    ILA1G=MLAT(ILOC)+YDFPSTRUCT%NFRSTLOFF
    ILA1=ILA1G-YDFPSTRUCT%NFRSTLOFF
    ! * Latitude of point 3:
    ILA2G =ILA1G+1
    ILA2=ILA2G-YDFPSTRUCT%NFRSTLOFF
    ! * Latitude of point 5:
    ILAG  =ILA1G-1
    ILA0=ILAG-YDFPSTRUCT%NFRSTLOFF
    ! * Latitude of point 11:
    ILA3G =ILA2G+1
    ILA3=ILA3G-YDFPSTRUCT%NFRSTLOFF

    ILO =MLONN(ILOC)
    ILO1=MLON (ILOC)
    ILO2=MLOS (ILOC)
    ILO3=MLOSS(ILOC)

    KL0(JLEN,1)=YDFPSTRUCT%NSLOFF(ILA0)+YDFPSTRUCT%NSLEXT(ILO ,ILA0)
    KL0(JLEN,2)=YDFPSTRUCT%NSLOFF(ILA1)+YDFPSTRUCT%NSLEXT(ILO1,ILA1)
    KL0(JLEN,3)=YDFPSTRUCT%NSLOFF(ILA2)+YDFPSTRUCT%NSLEXT(ILO2,ILA2)
    KL0(JLEN,4)=YDFPSTRUCT%NSLOFF(ILA3)+YDFPSTRUCT%NSLEXT(ILO3,ILA3)

  ENDDO

ENDIF

!     ----------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPSCAW',1,ZHOOK_HANDLE)

END SUBROUTINE FPSCAW
