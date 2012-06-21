!ocl list_copy(32,IADDR)
!ocl list_copy(32,KFPEXT)
SUBROUTINE FPSCAW(KFRSTLOFF,&
 & KPROMA,KLEN,KSTART,KEND,KGLN,KGLX,&
 & KDIM1N,KDIM1X,KDIM2N,KDIM2X,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDX,KSTALAT,KFPEXT,KW,KGL1,&
 & KLONN,KLON,KLOS,KLOSS,KLA,KL0,KFPCT)  

#ifdef DOC
!     ------------------------------------------------------------------
!**** *FPSCAW  -  FULL-POS:
!                 Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16

!                 Once known the coordinates 
!                 (DM-local ilon, DM-local ilat) of the points numbered 
!                 13, 7, 9, 15 (respectively (KLONN,KLA-1), (KLON,KLA),
!                 (KLOS,KLA+1), (KLOSS,KLA+2)), one computes the position
!                 irof=KL0(ilen,inumlat) in the interpolation buffer
!                 dimensioned with KPROMA. KL0(.,inumlat =1,2,3,4) correspond 
!                 respectively with (KLONN,KLA-1), (KLON,KLA),
!                 (KLOS,KLA+1), (KLOSS,KLA+2), 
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
!        KDIM1N,KDIM1X and KW are DM-global.
!        KDLUN,KDLUX,KDGUN,KDGUX are DM-global.
!        All the other following quantities involved in DM computations 
!         are DM-local.

!        INPUT:
!          KFRSTLOFF  - Difference 'DM-global numbering of latitudes' -
!                       'DM-local numbering of latitudes'
!                       KFRSTLOFF=0 if not distributed memory.
!          KPROMA     - first horizontal dimension for interpolation buffers.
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
!          KFLDX      - number of the last field.
!          KSTALAT    - start address.
!                       If not distributed memory, for a latitude IGL, 
!                       KSTALAT(IGL) is the address of the element corresponding
!                       to (ILON=0,IGL) in the KLEN arrays.
!          KFPEXT     - FULL-POS interpolation buffer extend latitudes over
!                       poles support (see SUSC2 for allocation).
!          KW         - kind of interpolation.
!                       = 3 ==> 12 or 4 points interpolation
!                       = 0 ==> buffer transfers instead of interpolations
!          KGL1       - first (local) latitude in working packet.
!          KLONN      - DM-local 'ilon' of the point numbered 13.
!          KLON       - DM-local 'ilon' of the point numbered 7.
!          KLOS       - DM-local 'ilon' of the point numbered 9.
!          KLOSS      - DM-local 'ilon' of the point numbered 15.
!          KLAT       - DM-local 'ilat' of the point numbered 1.   
!          KFPCT      - pp packet pointer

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
!        Called by FPOSHOR, CPCLIMI, CPCLIMO.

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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         The consequence is that the two dummy arguments LDPOLMODEL,LDPOLFPOS
!         disappear (always false), dummy argument KDGLG becomes useless and
!         disappears.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        Modified : 2000-03-01 by  Jaouad Boutahar (bilinear interpolation)
!     ----------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1N 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1X 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2N 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2X 
INTEGER(KIND=JPIM),INTENT(IN)    :: KW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM)               :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTALAT(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPEXT(KDIM1N:KDIM1X,KDIM2N:KDIM2X) 
INTEGER(KIND=JPIM)               :: KGL1 ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KLONN(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOS(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOSS(KLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLA(KLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KLEN,KW+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCT 
!     INPUT:
!     OUTPUT:
INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IFLDOFF, ILA0, ILA1, ILA1G, ILA2, ILA2G,&
 & ILA3, ILA3G, ILAG, ILO, ILO1, ILO2, ILO3, &
 & IPCT, JGLLOC, JLEN  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     IADDR : start adress 0 of each latitude in the interpolation buffer
!     ----------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (LHOOK) CALL DR_HOOK('FPSCAW',0,ZHOOK_HANDLE)
DO JGLLOC=KGLN,KGLX
  IADDR(JGLLOC)=KSTALAT(JGLLOC)
ENDDO
IPCT=KFPCT
IFLDOFF=1

!     ----------------------------------------------------------------

!*       2.    COMPUTE ADRESSES
!              ----------------

IF (KW  == 0) THEN

!        2.1  Pointer for  buffer transfer

  DO JLEN=KSTART,KEND

!         * Block offset :
    KL0(JLEN,1)=KPROMA*IFLDOFF*(IPCT-1) + JLEN

  ENDDO

ELSEIF (KW  == 3) THEN

!        2.2  Pointer for 12 points interpolations and bilinear interpolation.

  DO JLEN=KSTART,KEND

!         * Latitude of point 1:
    ILA1G=KLA(JLEN)+KFRSTLOFF
    ILA1=MIN(MAX(ILA1G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 3:
    ILA2G =ILA1G+1
    ILA2=MIN(MAX(ILA2G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 5:
    ILAG  =ILA1G-1
    ILA0=MIN(MAX(ILAG,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 11:
    ILA3G =ILA2G+1
    ILA3=MIN(MAX(ILA3G,KDGUN),KDGUX)-KFRSTLOFF

    ILO =MIN(MAX(KLONN(JLEN),KDLUN-1),KDLUX-1)
    ILO1=MIN(MAX(KLON (JLEN),KDLUN-1),KDLUX-1)
    ILO2=MIN(MAX(KLOS (JLEN),KDLUN-1),KDLUX-1)
    ILO3=MIN(MAX(KLOSS(JLEN),KDLUN-1),KDLUX-1)

    KL0(JLEN,1)=IADDR(ILA0)+KFPEXT(ILO ,ILA0)
    KL0(JLEN,2)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)
    KL0(JLEN,3)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)
    KL0(JLEN,4)=IADDR(ILA3)+KFPEXT(ILO3,ILA3)

  ENDDO

ELSE
  CALL ABOR1('FPSCAW : INTERNAL ERROR ON KW')
ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPSCAW',1,ZHOOK_HANDLE)
END SUBROUTINE FPSCAW

