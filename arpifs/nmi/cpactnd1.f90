      SUBROUTINE CPACTND1(KGL1,KGL2,KSTART,KPROF,KPCT,KWORK,PWORK,
     &                    PTENDU,PTENDV,PTENDT,PTNDPS)


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LIODTND
      USE YOMCT3   , ONLY : NSTEP
      USE YOMNMIA  , ONLY : NACUMTS
      USE YOMDYN   , ONLY : TDT
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMIOS   , ONLY : NIODTND
      USE YOMGTNB  , ONLY : NWFADT   ,GTNBUF   ,NSTAGTNB
      USE YOMGEM   , ONLY : NMEN

#ifdef DOC

!**** *CPACTND1*  - ACCUMULATION OF DIABATIC TENDENCIES - PART 1.

!     Purpose.
!     --------

!        Accumulation of diabatic tendencies.

!**   Interface.
!     ----------
!        *CALL* *CPACTND1(..)

!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
!        KSTART    : start adress in buffer
!        KPROF     : end adress in buffer
!        KPCT      : packet number
!        KWORK     : dimension of PWORK
!        PWORK     : work space for Fourier transforms
!        PTENDU    : tendency for u
!        PTENDV    : tendency for v
!        PTENDT    : tendency for T
!        PTNDPS    : tendency for ps

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        At each time step, after the call to physical parametrisations
!        (in ARPEGE : APLPAR, CPTEND, CPUTQY), the tendencies due to
!        the physics alone are accumulated in ZTTN, ZUTN, ZVTN, ZSPTN
!        arrays and stored in ZGTN / GTNBUF after Fourier transform.

!        The first few time steps (NACUMTS) are ignored, to avoid
!        contributions from rapid adjustments in the first few steps.

!        The tendencies are accumulated in Fourier space at a truncation
!        consistent with their subsequent use in the NMI based on the
!        NFILTM and NFILTN parameters (NWFADT).

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-04-11
!      P. MARQUET : 91-04-01 : GPC --> CPG. Physic is called before dynamic.
!      M. Hamrud  : 92-02-01 : IO - scheme / corrected 92-08-04
!       D. GIARD  : 92-04-13 : use of U,V tendencies
!       D. GIARD  : 92-05-25 : use of T,ps tendencies
!       D. GIARD  : 92-11-09 : overflow in GTNBUF corrected (ILENMAX)
!       D. GIARD  : 93-05-24 : ACUMTND1 --> CPACTND1,
!                            to avoid confusion with french physics package
!         ECMWF              : correction of bug in MIO
!       L. ISAKSEN: 96-02-20 : NFLEV --> NFLEVG, F90-style
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PWORK(KWORK)
      REAL PTENDU(NPROMA,NFLEVG), PTENDV(NPROMA,NFLEVG)
      REAL PTENDT(NPROMA,NFLEVG), PTNDPS(NPROMA)
      REAL ZUTN(NPROMA,NFLEVG), ZVTN(NPROMA,NFLEVG)
      REAL ZTTN(NPROMA,NFLEVG), ZSPTN(NPROMA)
      REAL ZGTN((((3*NFLEVG+1)*(KGL2-KGL1+1)*2*NWFADT-1)/512+1)*512)
      INTEGER LOC
!     ------------------------------------------------------------------

!*        1.    INITIALISATION STEPS.
!               -------------- ------


      ZDT = 1./TDT

      IF (NSTEP.GE.NACUMTS-1) THEN

!*        1.1   COMPUTE TENDENCIES

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            ZTTN(JROF,JLEV)= PTENDT(JROF,JLEV)
            ZUTN(JROF,JLEV)= PTENDU(JROF,JLEV)
            ZVTN(JROF,JLEV)= PTENDV(JROF,JLEV)
          ENDDO
        ENDDO

        DO JROF=KSTART,KPROF
          ZSPTN(JROF)= PTNDPS(JROF)
        ENDDO

!*        1.2  FOURIER TRANSFORM TENDENCIES.

        CALL FTDIR(KGL1,KGL2,ZTTN,PWORK,KWORK,NFLEVG)
        CALL FTDIR(KGL1,KGL2,ZUTN,PWORK,KWORK,NFLEVG)
        CALL FTDIR(KGL1,KGL2,ZVTN,PWORK,KWORK,NFLEVG)
        CALL FTDIR(KGL1,KGL2,ZSPTN,PWORK,KWORK,1)

!*        1.3  READ IN PREVIOUSLY ACC. TEND.

        IFIELDS=3*NFLEVG+1
        ILENN=IFIELDS*(KGL2-KGL1+1)*2*NWFADT
        ILENRN=((ILENN-1)/512+1)*512
        ILENMAX=0
        DO JGL=KGL1,KGL2
          ILENMAX=ILENMAX+IFIELDS*2*MIN(NWFADT,NMEN(JGL))
        ENDDO

        IF (NSTEP.GE.NACUMTS) THEN
          IF (LIODTND) THEN
            IRECTN=KPCT-NDGSA+1
            IZGTN=LOC(ZGTN)
            CALL MIOREAD(NIODTND,IRECTN,ILENRN,IZGTN,'WAIT')

!*       1.4  COPY FROM MEMORY BUFFER

          ELSE
            DO J=1,ILENMAX
              ZGTN(J)=GTNBUF(NSTAGTNB(KPCT)+J)
            ENDDO
          ENDIF

!*       1.5  IF START OF ACCUMULATION ZERO ARRAY

        ELSE
          DO J=1,ILENMAX
            ZGTN(J)=0.
          ENDDO
        ENDIF

!*       1.6  ADD TO ACCUMULATED TENDENCIES

        II=0
        DO JGL=KGL1,KGL2
          DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*MIN(NWFADT,NMEN(JGL))
            DO JLEV=1,NFLEVG
              II=II+1
              ZGTN(II)=ZGTN(II)+ZTTN(JLON,JLEV)
              II=II+1
              ZGTN(II)=ZGTN(II)+ZUTN(JLON,JLEV)
              II=II+1
              ZGTN(II)=ZGTN(II)+ZVTN(JLON,JLEV)
            ENDDO
            II=II+1
            ZGTN(II)=ZGTN(II)+ZSPTN(JLON)
          ENDDO
        ENDDO

!*       1.7       WRITE OUT BUFFER

        IF (LIODTND) THEN
          IRECTN=KPCT-NDGSA+1
          IZGTN=LOC(ZGTN)
          CALL MIOWRITE(NIODTND,IRECTN,ILENRN,IZGTN,'WAIT')

!*       1.8       COPY TO MEMORY BUFFER

        ELSE
          DO J=1,ILENMAX
            GTNBUF(NSTAGTNB(KPCT)+J)=ZGTN(J)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPACTND1
