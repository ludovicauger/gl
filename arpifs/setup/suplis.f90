      SUBROUTINE SUPLIS(KNSMIN,KNSMAX,KDGLX,DDSINTA,LDPNM,
     &                  PNM,DDPNM,DDA,DDI)

#ifdef DOC

!**** *SUPLIS* - Interface for Legendre polynoms computation.

!      Purpose.
!      --------
!         Computes Legendre polynoms for a set of latitudes.
!         Real PNM(m,n) are stored for all latitudes, for n
!          between 0 and KNSMAX, for m between 0 and KNSMIN (if LDPNM=.T.).
!         Double precision DDPNM are stored for the last latitude only.
!         The address of the Legendre Polynomial PNM(n,m) is :
!            PNM(.,IRDEB(m)+KNSMAX-n)

!**    Interface.
!      ----------
!        *CALL* *SUPLIS(KNSMIN,KNSMAX,KDGLX,DDSINTA,LDPNM,
!                       PNM,DDPNM,DDA,DDI)

!      Explicit arguments
!      ------------------

!       KNSMIN     - lower troncature.                        (input)
!       KNSMAX     - upper troncature.                        (input)
!       KDGLX      - number of latitudes where Legendre
!                     polynoms have to be computed.           (input)
!       DDSINTA    - sinus of the latitudes where Legendre    (input)
!                     polynoms have to be computed.
!       LDPNM      - .T. : PNM is computed.
!                    .F. : PNM is not computed.               (input)
!       PNM        - Legendre polynoms (real compacted data). (output)
!       DDPNM      - Legendre polynoms for the last latitude
!                     KDGLX (double precision not compacted
!                     data).                                  (output)
!       DDA        - Double precision (SQRT(2n+1)).           (output)
!       DDI        - Double precision (n).                    (output)

!      Implicit arguments
!      ------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------

!      Externals.
!      ---------
!         Calls SUPOL.
!         Called by SUDIL and SUROT.

!      Author.
!      -------
!         K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!      Modifications.
!      --------------
!         Original : JUNE 1993.
!         K. YESSAD (APRIL 1998): replace some integer multiplications by
!           double precision multiplications to avoid integer floating point
!           exception (> 2**31) when using high truncations ( KNSMAX > 640 ) 
!           and 32 bits integers.

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!     INPUT:
      DOUBLE PRECISION DDSINTA(KDGLX)
!     OUTPUT:
      REAL PNM(KDGLX,
     &  (KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1))
      DOUBLE PRECISION DDPNM(0:KNSMAX,0:KNSMAX)
      DOUBLE PRECISION DDA(0:KNSMAX),DDI(0:KNSMAX)
!     LOCAL:
      DOUBLE PRECISION DLC(0:KNSMAX,0:KNSMAX)
      DOUBLE PRECISION DLD(0:KNSMAX,0:KNSMAX)
      DOUBLE PRECISION DLE(0:KNSMAX,0:KNSMAX)
      DOUBLE PRECISION DLB(0:KNSMAX)
      DOUBLE PRECISION DLF(0:KNSMAX)
      DOUBLE PRECISION DLG(0:KNSMAX)
      DOUBLE PRECISION DLH(0:KNSMAX)
      INTEGER IRDEB(0:KNSMIN)

      INTEGER, PARAMETER :: JPKS=KIND(PNM)
      INTEGER, PARAMETER :: JPKD=KIND(DDPNM)

!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

      IQUAD=1

      IF (LDPNM) THEN
        DO JM=0,KNSMIN
          IRDEB(JM)
     &     =1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-JM)/2
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!*        2. Computes Legendre Polynomials.
!            ------------------------------

      DO JN=3,KNSMAX
        DO JM=2,JN-1
          DLC(JN,JM)=SQRT((REAL(2*JN+1,JPKD)*REAL(JN+JM-1,JPKD)*
     &     REAL(JN+JM-3,JPKD))
     &     /(REAL(2*JN-3,JPKD)*REAL(JN+JM,JPKD)*REAL(JN+JM-2,JPKD)))
          DLD(JN,JM)=SQRT((REAL(2*JN+1,JPKD)*REAL(JN+JM-1,JPKD)*
     &     REAL(JN-JM+1,JPKD))
     &     /(REAL(2*JN-1,JPKD)*REAL(JN+JM,JPKD)*REAL(JN+JM-2,JPKD)))
          DLE(JN,JM)=SQRT(REAL((2*JN+1)*(JN-JM),JPKD)
     &     /REAL((2*JN-1)*(JN+JM),JPKD))
        ENDDO
      ENDDO

      DO JN=1,KNSMAX
        DDA(JN)=SQRT(REAL(2*JN+1,JPKD))
        DLB(JN)=SQRT(REAL(2*JN+1,JPKD)/REAL(JN*(JN+1),JPKD))
        DLF(JN)=REAL(2*JN-1,JPKD)/REAL(JN,JPKD)
        DLG(JN)=REAL(JN-1,JPKD)/REAL(JN,JPKD)
        DLH(JN)=SQRT(REAL(2*JN+1,JPKD)/REAL(2*JN,JPKD))
        DDI(JN)=REAL(JN,JPKD)
      ENDDO

      DO JGL=1,KDGLX

        CALL SUPOL(KNSMAX,DDSINTA(JGL),DDPNM,DDA,DLB,DLC,DLD,DLE,
     &   DLF,DLG,DLH,DDI)

        IF (LDPNM) THEN
          DO JM=0,KNSMIN
            DO JN=JM,KNSMAX
              PNM(JGL,IRDEB(JM)+KNSMAX-JN)=REAL(DDPNM(JM,JN),JPKS)
            ENDDO
          ENDDO
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPLIS


