      SUBROUTINE COBSLAGAD(KGL1,KGL2,KASLB1,LDMVO5,PB1)

!**** *COBSLAGAD* - Observation horizontal interpolation lagged part .

!     Purpose.
!     --------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ----------
!        *CALL* *COBSLAGAD(...)*

!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
!        PB1       : fields buffer for interpolation at observation points
!        LDMVO5    : transmitted to OBSHOR

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF documentation

!     Author.
!     -------
!        Drasko Vasiljevic and Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original  : 92-03-21
!     F.Bouttier : 95-12-07   Introduce LDMVO5 in interfaces, remove CDCONF
!     L. Isaksen : 96-02-20   NFLEV --> NFLEVG
!     F.Taillefer: 97-05-27   Add DL and DM arrays
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGUN    ,
     &            NDGUX    ,NFLEVG
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LCANARI  ,LELAM    ,
     &            LMESSP
      USE YOMSC2   , ONLY : NSLBCT   ,NBFPOB1  ,NLATPBF  ,NLOCKOB1 ,
     &            NSLWIDE  ,NOBB1    ,NFLDOBB1 ,NLENOBB1 ,NOBB1EV
      USE YOMPHY   , ONLY : LSOLV
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMLEG   , ONLY : RLATI
      USE YOMCMHDR , ONLY : NCMLAT   ,NCMTLA
      USE YOMANCS  , ONLY : RMDI
      USE YOMECTAB , ONLY : MPROMOBS ,NTSLTOB  ,NTSLOTNO
      USE YOMKALO  , ONLY : NKALO
      USE YOMGLOBS , ONLY : MAPRECVOBSAD

      IMPLICIT LOGICAL (L)


      LOGICAL,INTENT(IN) :: LDMVO5
      INTEGER,INTENT(IN) :: KGL1,KGL2
      REAL,INTENT(INOUT) :: PB1  (KASLB1,NFLDOBB1,NOBB1)

      INTEGER IBUFP1(NDGSA:NDGEN)

      INTERFACE
#include "mgetbuf.h"
      END INTERFACE
!    -------------------------------------------------------------------
!*       1.    Interface to global arrays.
!              ---------------------------

!*       1.2   BUFFER OFFSETS

      IOBBUF1 = 1
      IOBB1U  = IOBBUF1
      IOBB1V  = IOBB1U   + NFLEVG
      IOBB1T  = IOBB1V   + NFLEVG
      IOBB1Q  = IOBB1T   + NFLEVG
      IOBB1CLW= IOBB1Q   + NFLEVG
      IOBB1CC = IOBB1CLW + NFLEVG
      IOBB1SP = IOBB1CC  + NFLEVG
      IOBB1TS = IOBB1SP  + 1
      IOBB1WS = IOBB1TS  + 1
      IOBB1SN = IOBB1WS  + 1
      IOBB1Z0 = IOBB1SN  + 1
      IOBB1WL = IOBB1Z0  + 1
      IOBB1OR = IOBB1WL  + 1
      IOBB1CO = IOBB1OR  + 1
      IOBB1DL = IOBB1CO  + 1
      IOBB1DM = IOBB1DL  + 1
      IOBB1AL = IOBB1DM  + 1
      IOBB1EM = IOBB1AL  + 1
      IOBB1LS = IOBB1EM  + 1
      IOBB1VG = IOBB1LS  + 1
      IOBB1PRW= IOBB1VG  + 1
      IOBB1PRS= IOBB1PRW + 1
      IF (LSOLV) THEN
        IOBB1ARG= IOBB1PRS + 1
        IOBB1SAB= IOBB1ARG + 1
        IOBB1HV = IOBB1SAB + 1
        IOBB1Z0H= IOBB1HV  + 1
      ENDIF

!*       1.3   BUFFER POINTER

      IF (.NOT.LMESSP) THEN
        IBUFP1(:) = 0
! NB:NDGUN>=NDGSA and NDGUX=<NDGEN
        DO JGL = MAX(KGL1-NSLWIDE,NDGUN), MIN(KGL2+NSLWIDE,NDGUX)
          IPCT = NLATPBF(JGL)
          IUSE = NSLBCT(2,IPCT)-NSLBCT(1,IPCT)+1
          IBUFP1(JGL)=MGETBUF(IPCT,IUSE,NBFPOB1,NOBB1,NLOCKOB1,NOBB1EV,
     &     LMLTSK,LLNEWB)
          IF (LLNEWB) THEN
            CALL ZERO(PB1(1,1,IBUFP1(JGL)),NLENOBB1,1,1)
          ENDIF
        ENDDO
      ENDIF

!    -------------------------------------------------------------------
!*       2.   LAGGED PART OF INTERPOLATION AT OBS. POINTS
!             -------------------------------------------

!*       2.1  INTERPOLATION AT OBS. POINTS

      IF (LMESSP) THEN
        ITS = NTSLOTNO
        IPROMB   = MAPRECVOBSAD(ITS)  
        IPROMBMP = NTSLTOB(ITS)
        ISTOSQN  = 1
        IENOSQN  = MAPRECVOBSAD(ITS)
        ISTART   = -999
        IEND     = -999
      ELSE
        ISTART = KGL1-1
        IF (KGL2 .EQ. NDGL) THEN
          IEND = NDGL + 1
        ELSE
          IEND = KGL2
        ENDIF
        IF (LCANARI.AND.NCONF/100.NE.3) THEN
          ISTOSQN = 1
          IENOSQN = NOBTOT
          IPROMB  = 0

          DO JOBS=1,NOBTOT
            ICURPO = MOBPNT(JOBS)
            ZLAT   = ROBSAR(ICURPO+NCMTLA)
!        Note: LELAM case not coded for AD
            IF (LELAM) THEN
              IF (ZLAT.EQ.RMDI) CYCLE
              IF (ZLAT.GE.ISTART.AND.ZLAT.LE.IEND) IPROMB = IPROMB+1
            ELSE
              ZGL1 = RLATI(ISTART)
              ZGL2 = RLATI(IEND)
              IF(ZLAT.LE.ZGL1.AND.ZLAT.GE.ZGL2) IPROMB = IPROMB+1
            ENDIF
          ENDDO  

!*           2.1.2 EKF Case

        ELSEIF (NCONF/100.EQ.3) THEN
!        NKALO in common YOMKALO has been set in COVOPOB
!        It is the number of the single obs to process
          ICURPO = MOBPNT(NKALO)
          ZLAT = ROBSAR(ICURPO+NCMLAT)
          ZGL1 = RLATI(ISTART)
          ZGL2 = RLATI(IEND)
          IF(ZLAT.GT.ZGL1.OR.ZLAT.LT.ZGL2) THEN
            IPROMB = 0
          ELSE  
            ISTOSQN = NKALO
            IENOSQN = NKALO
            IPROMB  = 1
          ENDIF  

!*        2.1.3 Variational analysis case

        ELSE
          ISTOSQN = 1
          IENOSQN = NTSLTOB(NTSLOTNO)
          IPCT    = NLATPBF(KGL1)
          IPROMB  = MPROMOBS(IPCT)
        ENDIF
        IPROMBMP = IPROMB
      ENDIF

!       Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
!             thus neither included in TL nor AD code.
      IF(IPROMB.GT.0.OR.IPROMBMP.GT.0) THEN
        CALL OBSHORAD(
     &   ISTART,IEND,IBUFP1,ISTOSQN,IENOSQN,KASLB1,
     &   IPROMB,IPROMBMP,
     &   PB1)
      ENDIF 

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COBSLAGAD
