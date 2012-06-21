!ocl list_copy(32,IADDR)
!ocl list_copy(32,KFPEXT)
      SUBROUTINE FPSCAW2(KFRSTLOFF,
     &                   LDMESSP,KAFPB1,KLEN,KSTART,KEND,KGLN,KGLX,
     &                   KDIM1N,KDIM1X,KDIM2N,KDIM2X,
     &                   KDLUN,KDLUX,KDGUN,KDGUX,
     &                   KFLDX,KSTALAT,KFPEXT,KBUFP,
     &                   KLONN,KLON,KLOS,KLA,KL0)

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
!        LDMESSP,KDIM1N,KDIM1X are DM-global.
!        KDLUN,KDLUX,KDGUN,KDGUX are DM-global.
!        All the other following quantities involved in DM computations 
!         are DM-local.

!        INPUT:
!          KFRSTLOFF  - Difference 'DM-global numbering of latitudes' -
!                       'DM-local numbering of latitudes'
!                       KFRSTLOFF=0 if not distributed memory.
!          LDMESSP    - .T./.F.: distributed/not distributed memory.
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
!          KFLDX      - number of the last field.
!          KSTALAT    - start address.
!                       If not distributed memory, for a latitude IGL, 
!                       KSTALAT(IGL) is the address of the element corresponding
!                       to (ILON=0,IGL) in the KLEN arrays.
!          KFPEXT     - FULL-POS interpolation buffer extend latitudes over
!                       poles support (see SUSC2 for allocation).
!          KBUFP      - position of the latitudes in the buffer.
!                       Used only if not distributed memory.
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

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KFRSTLOFF
      LOGICAL,INTENT(IN) :: LDMESSP
      INTEGER,INTENT(IN) :: KAFPB1,KLEN,KSTART,KEND,KGLN,KGLX
      INTEGER,INTENT(IN) :: KDIM1N,KDIM1X,KDIM2N,KDIM2X
      INTEGER,INTENT(IN) :: KDLUN,KDLUX,KDGUN,KDGUX,KFLDX
      INTEGER,INTENT(IN) :: KSTALAT(KGLN:KGLX)
      INTEGER,INTENT(IN) :: KFPEXT(KDIM1N:KDIM1X,KDIM2N:KDIM2X)
      INTEGER,INTENT(IN) :: KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) :: KLONN(KLEN),KLON(KLEN)
      INTEGER,INTENT(IN) :: KLOS(KLEN)
      INTEGER,INTENT(IN) :: KLA(KLEN) 
!     OUTPUT:
      INTEGER,INTENT(OUT) :: KL0(KLEN,0:2)
!     LOCAL:
      INTEGER IADDR(KGLN:KGLX)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      DO JGLLOC=KGLN,KGLX
        IF (LDMESSP) THEN
          IADDR(JGLLOC)=KSTALAT(JGLLOC)-KAFPB1
        ELSE
          IADDR(JGLLOC)=KSTALAT(JGLLOC)-KAFPB1
     &     +KAFPB1*(KFLDX*(KBUFP(JGLLOC)-1))
        ENDIF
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

      RETURN
      END SUBROUTINE FPSCAW2


