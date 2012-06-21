!ocl list_copy(32,IADDR)
!ocl list_copy(32,KFPEXT)
      SUBROUTINE FPSCAW(LDPOLMODEL,LDPOLFPOS,KDGLG,KFRSTLOFF,
     &                  LDMESSP,KAFPB1,KLEN,KSTART,KEND,KGLN,KGLX,
     &                  KDIM1N,KDIM1X,KDIM2N,KDIM2X,
     &                  KDLUN,KDLUX,KDGUN,KDGUX,
     &                  KFLDX,KSTALAT,KFPEXT,KBUFP,KBINL,
     &                  KLONN,KLON,KLOS,KLOSS,KLA,KL0)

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
!                 dimensioned with KAFPB1. KL0(.,inumlat =0,1,2,3) correspond 
!                 respectively with (KLONN,KLA-1), (KLON,KLA),
!                 (KLOS,KLA+1), (KLOSS,KLA+2), 
!                 i.e. resp. points numbered 13, 7, 9
!                 and 15 (for consistency with routine LASCAW).

!                 If LDPOLMODEL is .true. and LDPOLFPOS is .false. latitudes 
!                 0 and KDGLG+1 are not used for FULL-POS interpolations,
!                 a latitude jump can occur if latitude 0 or KDGLG+1 is 
!                 between latitude of points 5 and 6 and
!                 latitude of points 11 and 12. Case LDPOLFPOS=.TRUE. and
!                 LDPOLMODEL=.FALSE. is not coded.

!                 This routine has been written after LASCAW.
!                 SUHOW+FPSCAW for FULL-POS plays the same part as LASCAW
!                 for semi-Lagrangian or observation interpolations.

!                 Computations are DM-local if distributed memory.

!**   Interface.
!     ----------
!        *CALL* *FPSCAW(...)

!        Explicit arguments :
!        --------------------
!        LDPOLMODEL,LDPOLFPOS,KDGLG,LDMESSP,KDIM1N,KDIM1X  
!        and KBINL are DM-global.
!        KDLUN,KDLUX,KDGUN,KDGUX are DM-global.
!        All the other following quantities involved in DM computations 
!         are DM-local.

!        INPUT:
!          LDPOLMODEL - use of points at the poles in the model integration.
!          LDPOLFPOS  - use of points at the poles in FULL-POS interpolations.
!          KDGLG      - global numbering of latitudes is between 1 and KDGLG,
!                       poles are latitudes 0 and KDGLG+1 if LDPOLMODEL=.TRUE..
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
!          KBINL      - kind of interpolation.
!                       = 0 ==> 12 points interpolation
!                       = 1 ==> bilinear interpolation
!          KLONN      - DM-local 'ilon' of the point numbered 13.
!          KLON       - DM-local 'ilon' of the point numbered 7.
!          KLOS       - DM-local 'ilon' of the point numbered 9.
!          KLOSS      - DM-local 'ilon' of the point numbered 15.
!          KLAT       - DM-local 'ilat' of the point numbered 1.   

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

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     INPUT:
      LOGICAL,INTENT(IN) :: LDPOLMODEL,LDPOLFPOS
      INTEGER,INTENT(IN) :: KDGLG,KFRSTLOFF
      LOGICAL,INTENT(IN) :: LDMESSP
      INTEGER,INTENT(IN) :: KAFPB1,KLEN,KSTART,KEND,KGLN,KGLX
      INTEGER,INTENT(IN) :: KDIM1N,KDIM1X,KDIM2N,KDIM2X
      INTEGER,INTENT(IN) :: KDLUN,KDLUX,KDGUN,KDGUX,KFLDX,KBINL
      INTEGER,INTENT(IN) :: KSTALAT(KGLN:KGLX)
      INTEGER,INTENT(IN) :: KFPEXT(KDIM1N:KDIM1X,KDIM2N:KDIM2X)
      INTEGER,INTENT(IN) :: KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) :: KLONN(KLEN),KLON(KLEN)
      INTEGER,INTENT(IN) :: KLOS(KLEN),KLOSS(KLEN)
      INTEGER,INTENT(IN) :: KLA(KLEN) 
!     OUTPUT:
      INTEGER,INTENT(OUT) :: KL0(KLEN,0:3)
!     LOCAL:
      INTEGER IADDR(KGLN:KGLX)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IF((.NOT.LDPOLMODEL).AND.LDPOLFPOS) THEN
        CALL ABOR1
     &   (' FPSCAW : LDPOLMODEL=.F. and LDPOLFPOS=.T. not coded ')
      ENDIF

      LLCONTIG=.NOT.(LDPOLMODEL.AND.(.NOT.LDPOLFPOS))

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

!        1.01  Pointer for bilinear interpolations.

      IF ((KBINL.EQ.1).AND.(.NOT.LLCONTIG)) THEN

!       Latitudes of points 1,3 are not always contiguous,
!       their DM-global number is never 0 or KDGLG+1.
!       KLA,KLON,KLOS are already corrected.

        DO JLEN=KSTART,KEND

!         * Latitude of point 1:
          ILA1G=KLA(JLEN)+KFRSTLOFF
          ILA1=MIN(MAX(ILA1G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 3:
          ILA2G =ILA1G+1
!         * Add 1 to ILA2G if ILA2G=0 or ILA2G=KDGLG+1:
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G))
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G-(KDGLG+1)))
          ILA2=MIN(MAX(ILA2G,KDGUN),KDGUX)-KFRSTLOFF

          ILO1=MIN(MAX(KLON(JLEN),KDLUN-1),KDLUX-1)
          ILO2=MIN(MAX(KLOS(JLEN),KDLUN-1),KDLUX-1)

          KL0(JLEN,1)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)+KAFPB1
          KL0(JLEN,2)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)+KAFPB1

        ENDDO

      ENDIF

      IF ((KBINL.EQ.1).AND.LLCONTIG) THEN

!       Latitudes of points 1,3 are always contiguous.

        DO JLEN=KSTART,KEND

!         * Latitude of point 1:
          ILA1G=KLA(JLEN)+KFRSTLOFF
          ILA1=MIN(MAX(ILA1G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 3:
          ILA2G =ILA1G+1
          ILA2=MIN(MAX(ILA2G,KDGUN),KDGUX)-KFRSTLOFF

          ILO1=MIN(MAX(KLON(JLEN),KDLUN-1),KDLUX-1)
          ILO2=MIN(MAX(KLOS(JLEN),KDLUN-1),KDLUX-1)

          KL0(JLEN,1)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)+KAFPB1
          KL0(JLEN,2)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)+KAFPB1

        ENDDO

      ENDIF

!        1.02  Pointer for 12 points interpolations.

      IF ((KBINL.EQ.0).AND.(.NOT.LLCONTIG)) THEN

!       Latitudes of points 5,1,3,11 are not always contiguous.
!       their DM-global number is never 0 or KDGLG+1.
!       KLA,KLONN,KLON,KLOS,KLOSS are already corrected.

        DO JLEN=KSTART,KEND

!         * Latitude of point 1:
          ILA1G=KLA(JLEN)+KFRSTLOFF
          ILA1=MIN(MAX(ILA1G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 3:
          ILA2G =ILA1G+1
!         * Add 1 to ILA2G if ILA2G=0 or ILA2G=KDGLG+1:
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G))
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G-(KDGLG+1)))
          ILA2=MIN(MAX(ILA2G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 5:
          ILAG  =ILA1G-1
!         * Substract 1 to ILAG if ILAG=0:
          ILAG  =ILAG-MAX(0,1-ABS(ILAG))
          ILA0=MIN(MAX(ILAG,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 11:
          ILA3G =ILA2G+1
!         * Add 1 to ILA3G if ILA3G=KDGLG+1:
          ILA3G =ILA3G+MAX(0,1-ABS(ILA3G-(KDGLG+1)))
          ILA3=MIN(MAX(ILA3G,KDGUN),KDGUX)-KFRSTLOFF

          ILO =MIN(MAX(KLONN(JLEN),KDLUN-1),KDLUX-1)
          ILO1=MIN(MAX(KLON (JLEN),KDLUN-1),KDLUX-1)
          ILO2=MIN(MAX(KLOS (JLEN),KDLUN-1),KDLUX-1)
          ILO3=MIN(MAX(KLOSS(JLEN),KDLUN-1),KDLUX-1)

          KL0(JLEN,0)=IADDR(ILA0)+KFPEXT(ILO ,ILA0)+KAFPB1
          KL0(JLEN,1)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)+KAFPB1
          KL0(JLEN,2)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)+KAFPB1
          KL0(JLEN,3)=IADDR(ILA3)+KFPEXT(ILO3,ILA3)+KAFPB1

        ENDDO

      ENDIF

      IF ((KBINL.EQ.0).AND.LLCONTIG) THEN

!       Latitudes of points 5,1,3,11 are always contiguous.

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

          KL0(JLEN,0)=IADDR(ILA0)+KFPEXT(ILO ,ILA0)+KAFPB1
          KL0(JLEN,1)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)+KAFPB1
          KL0(JLEN,2)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)+KAFPB1
          KL0(JLEN,3)=IADDR(ILA3)+KFPEXT(ILO3,ILA3)+KAFPB1

        ENDDO

      ENDIF

!     ----------------------------------------------------------------

      RETURN
      END SUBROUTINE FPSCAW


