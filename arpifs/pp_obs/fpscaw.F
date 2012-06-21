!ocl list_copy(32,IADDR)
!ocl list_copy(32,KFPEXT)
      SUBROUTINE FPSCAW(KFRSTLOFF,
     &                  LDMESSP,KPROMA,KLEN,KSTART,KEND,KGLN,KGLX,
     &                  KDIM1N,KDIM1X,KDIM2N,KDIM2X,
     &                  KDLUN,KDLUX,KDGUN,KDGUX,
     &                  KFLDX,KSTALAT,KFPEXT,KBUFP,KW,KGL1,
     &                  KLONN,KLON,KLOS,KLOSS,KLA,KL0,KFPCT)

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
!        LDMESSP,KDIM1N,KDIM1X and KW are DM-global.
!        KDLUN,KDLUX,KDGUN,KDGUX are DM-global.
!        All the other following quantities involved in DM computations 
!         are DM-local.

!        INPUT:
!          KFRSTLOFF  - Difference 'DM-global numbering of latitudes' -
!                       'DM-local numbering of latitudes'
!                       KFRSTLOFF=0 if not distributed memory.
!          LDMESSP    - .T./.F.: distributed/not distributed memory.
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
!          KBUFP      - position of the latitudes in the buffer.
!                       Used only if not distributed memory.
!          KW         - kind of interpolation.
!                       = 3 ==> 12 points interpolation
!                       = 1 ==> bilinear interpolation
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

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KFRSTLOFF,KFPCT
      LOGICAL,INTENT(IN) :: LDMESSP
      INTEGER,INTENT(IN) :: KPROMA,KLEN,KSTART,KEND,KGLN,KGLX
      INTEGER,INTENT(IN) :: KDIM1N,KDIM1X,KDIM2N,KDIM2X
      INTEGER,INTENT(IN) :: KDLUN,KDLUX,KDGUN,KDGUX,KFLDX,KW
      INTEGER,INTENT(IN) :: KSTALAT(KGLN:KGLX)
      INTEGER,INTENT(IN) :: KFPEXT(KDIM1N:KDIM1X,KDIM2N:KDIM2X)
      INTEGER,INTENT(IN) :: KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) :: KLONN(KLEN),KLON(KLEN)
      INTEGER,INTENT(IN) :: KLOS(KLEN),KLOSS(KLEN)
      INTEGER,INTENT(IN) :: KLA(KLEN) 
!     OUTPUT:
      INTEGER,INTENT(OUT) :: KL0(KLEN,KW+1)
!     LOCAL:
      INTEGER IADDR(KGLN:KGLX)

!     IADDR : start adress 0 of each latitude in the interpolation buffer
!     ----------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IF (LDMESSP) THEN
        DO JGLLOC=KGLN,KGLX
          IADDR(JGLLOC)=KSTALAT(JGLLOC)
        ENDDO
        IPCT=KFPCT
        IFLDOFF=1
      ELSE
        DO JGLLOC=KGLN,KGLX
          IADDR(JGLLOC)=KSTALAT(JGLLOC)+KPROMA*(KFLDX*(KBUFP(JGLLOC)-1))
        ENDDO
        IPCT=KBUFP(KGL1)
        IFLDOFF=KFLDX
      ENDIF
 
!     ----------------------------------------------------------------

!*       2.    COMPUTE ADRESSES
!              ----------------

      IF (KW.EQ.0) THEN

!        2.1  Pointer for  buffer transfer

        DO JLEN=KSTART,KEND

!         * Block offset :
          KL0(JLEN,1)=KPROMA*IFLDOFF*(IPCT-1) + JLEN

        ENDDO

      ELSEIF (KW.EQ.1) THEN

!        2.2  Pointer for bilinear interpolations.

        DO JLEN=KSTART,KEND

!         * Latitude of point 1:
          ILA1G=KLA(JLEN)+KFRSTLOFF
          ILA1=MIN(MAX(ILA1G,KDGUN),KDGUX)-KFRSTLOFF

!         * Latitude of point 3:
          ILA2G =ILA1G+1
          ILA2=MIN(MAX(ILA2G,KDGUN),KDGUX)-KFRSTLOFF

          ILO1=MIN(MAX(KLON(JLEN),KDLUN-1),KDLUX-1)
          ILO2=MIN(MAX(KLOS(JLEN),KDLUN-1),KDLUX-1)

          KL0(JLEN,1)=IADDR(ILA1)+KFPEXT(ILO1,ILA1)
          KL0(JLEN,2)=IADDR(ILA2)+KFPEXT(ILO2,ILA2)

        ENDDO

      ELSEIF (KW.EQ.3) THEN

!        2.3  Pointer for 12 points interpolations.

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

      RETURN
      END SUBROUTINE FPSCAW


