      SUBROUTINE CPACTND2(KGL1,KGL2,KSTART,KPROF,KPCT,KWORK,PWORK,
     &                    PUT1,PVT1,PTT1,PQT1,PSPT1)


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LIODTND
      USE YOMCT3   , ONLY : NSTEP
      USE YOMNMIA  , ONLY : NACUMTS  ,NACUMTF
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMIOS   , ONLY : NIODTND
      USE YOMGTNB  , ONLY : NWFADT   ,GTNBUF   ,NSTAGTNB
      USE YOMGEM   , ONLY : NMEN

#ifdef DOC

!**** *CPACTND2*  - ACCUMULATION OF DIABATIC TENDENCIES - PART 2.

!     Purpose.
!     --------

!        Accumulation of diabatic tendencies.

!**   Interface.
!     ----------
!        *CALL* *CPACTND2(...)

!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
!        KSTART    : start adress in buffer
!        KPROF     : end adress in buffer
!        KPCT      : packet number
!        KWORK     : dimension of PWORK
!        PWORK     : work space for Fourier transforms
!        PUT1      : averaged diabatic tendency for u
!        PVT1      : averaged diabatic tendency for v
!        PTT1      : averaged diabatic tendency for T
!        PQT1      : averaged diabatic tendency for Q
!        PSPT1     : averaged diabatic tendency for sp

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        At the final timestep (NACUMTF), the model variables TT1, UT1,
!        VT1 and SPT1 are replaced by the averaged tendencies TTN, UTN,
!        VTN and SPTN (QT1=0).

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
!      D. Giard   : 92-05-25 : Diabatic tendency for ps
!      D. Giard   : 92-11-09 : overflow in GTNBUF corrected (ILENMAX)
!      D. Giard   : 93-05-24 : ACUMTND2 --> CPACTND2,
!                            to avoid confusion with french physics package
!      L. Isaksen : 96-02-20 : NFLEV --> NFLEVG, F90-style
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PWORK(KWORK)
      REAL PUT1(NPROMA,NFLEVG), PVT1(NPROMA,NFLEVG)
      REAL PTT1(NPROMA,NFLEVG), PQT1(NPROMA,NFLEVG), PSPT1(NPROMA)
      REAL ZGTN((((3*NFLEVG+1)*(KGL2-KGL1+1)*2*NWFADT-1)/512+1)*512)
      INTEGER LOC
!     ------------------------------------------------------------------

!*        1.    INITIALISATION STEPS.
!               -------------- ------


      IF (NSTEP.EQ.NACUMTF-1) THEN

!*        1.1  READ IN PREVIOUSLY ACC. TEND.

        IFIELDS=3*NFLEVG+1
        ILENN=IFIELDS*(KGL2-KGL1+1)*2*NWFADT
        ILENRN=((ILENN-1)/512+1)*512
        ILENMAX=0
        DO JGL=KGL1,KGL2
          ILENMAX=ILENMAX+IFIELDS*2*MIN(NWFADT,NMEN(JGL))
        ENDDO

        IF (LIODTND) THEN
          IRECTN=KPCT-NDGSA+1
          IZGTN=LOC(ZGTN)
          CALL MIOREAD(NIODTND,IRECTN,ILENRN,IZGTN,'WAIT')

!*       1.2  COPY FROM MEMORY BUFFER

        ELSE
          DO J=1,ILENMAX
            ZGTN(J)=GTNBUF(NSTAGTNB(KPCT)+J)
          ENDDO
        ENDIF

!*       1.3  COPY FROM ACC.TEND TO T1 ARRAYS

        PUT1(:,:)=0.
        PVT1(:,:)=0.
        PTT1(:,:)=0.

        PSPT1(:)=0.

        II=0
        DO JGL=KGL1,KGL2
          DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*MIN(NWFADT,NMEN(JGL))
            DO JLEV=1,NFLEVG
              II=II+1
              PTT1(JLON,JLEV)=ZGTN(II)
              II=II+1
              PUT1(JLON,JLEV)=ZGTN(II)
              II=II+1
              PVT1(JLON,JLEV)=ZGTN(II)
            ENDDO
            II=II+1
            PSPT1(JLON)=ZGTN(II)
          ENDDO
        ENDDO

!*        1.4  INVERSE FOURIER TRANSFORM ON TENDENCIES.

        CALL FTINV(KGL1,KGL2,PTT1,PWORK,KWORK,NFLEVG)
        CALL FTINV(KGL1,KGL2,PUT1,PWORK,KWORK,NFLEVG)
        CALL FTINV(KGL1,KGL2,PVT1,PWORK,KWORK,NFLEVG)
        CALL FTINV(KGL1,KGL2,PSPT1,PWORK,KWORK,1)

!     ------------------------------------------------------------------

!*       2.    NORMALISE ACCUMULATED DIABATIC TENDENCIES (LAST STEP)
!              --------- ----------- -------- ----------  ---------


        ZNORM = 1. / REAL(NACUMTF - NACUMTS + 1)

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PTT1(JROF,JLEV) = PTT1(JROF,JLEV) * ZNORM
            PUT1(JROF,JLEV) = PUT1(JROF,JLEV) * ZNORM
            PVT1(JROF,JLEV) = PVT1(JROF,JLEV) * ZNORM
          ENDDO
        ENDDO

        DO JROF=KSTART,KPROF
          PSPT1(JROF) = PSPT1(JROF) * ZNORM
        ENDDO

!     ------------------------------------------------------------------

!*       3.    SET Q ARRAY TO 0.
!              -----------------

        PQT1(:,:) = 0.

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPACTND2
