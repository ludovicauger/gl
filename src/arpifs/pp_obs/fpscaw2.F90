!ocl list_copy(32,IADDR)
!ocl list_copy(32,KFPEXT)
SUBROUTINE FPSCAW2(KFRSTLOFF,&
 & KAFPB1,KLEN,KSTART,KEND,KGLN,KGLX,&
 & KDIM1N,KDIM1X,KDIM2N,KDIM2X,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KSTALAT,KFPEXT,&
 & KLONN,KLON,KLOS,KLA,KL0)  

#ifdef DOC
!     ------------------------------------------------------------------
!**** *FPSCAW2 -  FULL-POS:
!                 Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16

!                 Once known the coordinates 
!                 (DM-local ilon, DM-local ilat) of the points numbered 
!                 13, 7, 9 (respectively (KLONN,KLA-1), (KLON,KLA),
!                 (KLOS,KLA+1)), one computes the position
!                 irof=KL0(ilen,inumlat) in the interpolation buffer
!                 dimensioned with KAFPB1. KL0(.,inumlat =0,1,2) correspond 
!                 respectively with (KLONN,KLA-1), (KLON,KLA),
!                 (KLOS,KLA+1), 
!                 i.e. resp. points numbered 13, 7
!                 and 9 (for consistency with routine LASCAW).

!                 Special version of FPSCAW used under FPMODPREC in a 
!                 particular case where location of the point I is the
!                 model point numbered 1.

!                 Computations are DM-local if distributed memory.

!**   Interface.
!     ----------
!        *CALL* *FPSCAW2(...)

!        Explicit arguments :
!        --------------------
!        KDIM1N,KDIM1X are DM-global.
!        KDLUN,KDLUX,KDGUN,KDGUX are DM-global.
!        All the other following quantities involved in DM computations 
!         are DM-local.

!        INPUT:
!          KFRSTLOFF  - Difference 'DM-global numbering of latitudes' -
!                       'DM-local numbering of latitudes'
!                       KFRSTLOFF=0 if not distributed memory.
!          KAFPB1     - first horizontal dimension for interpolation buffers.
!          KLEN       - horizontal dimension for interpolation point quantities.
!          KSTART     - first element of arrays where computations are 
!                       performed.
!          KEND       - depth of work.
!          KGLN       - lower dimension for DM-locally numbered latitude.
!          KGLX       - upper dimension for DM-locally numbered latitude.
!          KDIM1N     - lower bound for first dimension of KFPEXT.
!          KDIM1X     - upper bound for first dimension of KFPEXT.
!          KDIM2N     - lower bound for second dimension of KFPEXT.
!          KDIM2X     - upper bound for second dimension of KFPEXT.
!          KDLUN      - the right edge of C+I zone of LAM area.
!          KDLUX      - the left  edge of C+I zone of LAM area.
!          KDGUN      - the bottom edge of C+I zone of LAM area.
!          KDGUX      - the upper  edge of C+I zone of LAM area.
!          KSTALAT    - start address.
!                       If not distributed memory, for a latitude IGL, 
!                       KSTALAT(IGL) is the address of the element corresponding
!                       to (ILON=0,IGL) in the KLEN arrays.
!          KFPEXT     - FULL-POS interpolation buffer extend latitudes over
!                       poles support (see SUSC2 for allocation).
!          KLONN      - DM-local 'ilon' of the point numbered 13.
!          KLON       - DM-local 'ilon' of the point numbered 7.
!          KLOS       - DM-local 'ilon' of the point numbered 9.
!          KLAT       - DM-local 'ilat' of the point numbered 1.   

!        OUTPUT:
!          KL0        - index of the three western points 13, 7 and 9.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by FPMODPREC.

!     Reference.
!     ----------
!        Documentation about FULL-POS.

!     Author.
!     -------
!        K. YESSAD (MARCH 1997).

!     Modifications.
!     --------------
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1N 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1X 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2N 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2X 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTALAT(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPEXT(KDIM1N:KDIM1X,KDIM2N:KDIM2X) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLONN(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOS(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLA(KLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KLEN,0:2) 
!     OUTPUT:
INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: ILA0, ILA0G, ILA1, ILA1G, ILA2, ILA2G, ILO,&
 & ILO1, ILO2, JGLLOC, JLEN  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (LHOOK) CALL DR_HOOK('FPSCAW2',0,ZHOOK_HANDLE)
DO JGLLOC=KGLN,KGLX
  IADDR(JGLLOC)=KSTALAT(JGLLOC)-KAFPB1
ENDDO

!     ----------------------------------------------------------------

!*       1.    2D INTERPOLATIONS.
!              ------------------

DO JLEN=KSTART,KEND

!         * Latitude of current row:
  ILA1G=KLA(JLEN)+KFRSTLOFF
  ILA1=MIN(MAX(ILA1G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of southern row:
  ILA2G =ILA1G+1
  ILA2=MIN(MAX(ILA2G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of northern row:
  ILA0G =ILA1G-1
  ILA0=MIN(MAX(ILA0G,KDGUN),KDGUX)-KFRSTLOFF

  ILO =MIN(MAX(KLONN(JLEN),KDLUN),KDLUX)-1
  ILO1=MIN(MAX(KLON (JLEN),KDLUN),KDLUX)-1
  ILO2=MIN(MAX(KLOS (JLEN),KDLUN),KDLUX)-1

  KL0(JLEN,0)=IADDR(ILA0)+KFPEXT(ILO ,ILA0)+KAFPB1
  KL0(JLEN,1)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)+KAFPB1
  KL0(JLEN,2)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)+KAFPB1

ENDDO

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPSCAW2',1,ZHOOK_HANDLE)
END SUBROUTINE FPSCAW2

