      SUBROUTINE LCNORGGAD (KSTART,KPROF,PGELAM,PGELAT,PGM,
     & PUT0,PVT0,PTT0,PQT0,PSPT0,
     & PUPP,PVPP,PTPP,PQPP,PSPPP)

!**** *LCNORGGAD* - field localization

!     PURPOSE.
!     --------
!      To multiply the input field by a weight function in gridpoint space.

!**   INTERFACE.
!     ----------
!        *CALL* *LCNORGGAD(..)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KSTART    : first point of computations               (input)
!        KPROF     : last  point of computations               (input)
!        PGELAM    : longitude on the real earth               (input)
!        PGELAT    : latitude on the real earthh               (input)
!        PUT0      : zonal wind time t                         (input)
!        PVT0      : meridional wind time t                    (input)
!        PTT0      : temperature time t                        (input)
!        PQT0      : humidity time t                           (input)
!        PSPT0     : surface pressure variable time t          (input)

!        PUPP      : zonal wind postprocessed                  (output)
!        PVPP      : meridional wind postprocessed             (output)
!        PTPP      : temperature postprocessed                 (output)
!        PQPP      : humidity postprocessed                    (output)
!        PSPPP     : surface pressure variable postprocessed   (output)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!     The mask is defined :
!     - vertically: by the min (NLEVMIN) and max (NMAXLEV) level number
!       (the top of the atm has lev=1, the surface level lev=NFLEV);
!     - horizontally: it is defined by the NW (point 1) and the SE
!       (point 3) corners.
!     So we have: - by the south (ALAT3) and the north (ALAT1) latitude
!                 - by the west (ALON1) and the east (ALON3) longitude
!     (Greenwich has lon=0.0, and the long goes from 0.0 to 2.*RPI
!     - by variable type : LSELU,LSELV,LSELT,LSELQ,LSELSP for U,V,T,q,Ps
!        Be aware that only gridpoints within the mask will be selected, so
!     don't try to use it for small areas.

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department Technical Memos nos.196 and 197

!     AUTHOR.
!     -------
!        Roberto Buizza                     *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-02-03
!        P.Courtier 93-06-18 angles in radian
!        R. Buizza: 93-10-25
!        F. Bouttier: 94-02-08 add variable selection in DEFMASK
!        M.Hamrud   : 94-10-31 Cleaning
!        L.Isaksen  : 96-02-02 Call to DEFMASK avoided, DM option added
!        G.Hello    : 97-08-04 map factor for linear cost function
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMLCZ   , ONLY : NLEVMIN  ,NLEVMAX  ,ALAT1    ,ALON1    ,
     &            ALAT3    ,ALON3    ,LSELU    ,LSELV    ,LSELT    ,
     &            LSELQ    ,LSELSP
      USE YOMCST   , ONLY : RPI
      USE YOMSENS  , ONLY : NJROPT

      IMPLICIT LOGICAL (L)



      REAL    PGELAM(NPROMA),          PGELAT(NPROMA)
      REAL    PGM(NPROMA)
      REAL    PUT0(NPROMA,NFLEVG),     PVT0(NPROMA,NFLEVG)
      REAL    PTT0(NPROMA,NFLEVG),     PQT0(NPROMA,NFLEVG)
      REAL    PSPT0(NPROMA)
      REAL    PUPP(NPROMA,NFLEVG),     PVPP(NPROMA,NFLEVG)
      REAL    PTPP(NPROMA,NFLEVG),     PQPP(NPROMA,NFLEVG)
      REAL    PSPPP(NPROMA)

      REAL ZMASK(NPROMA)
!     ------------------------------------------------------------------

!*    1. Define the gg mask.
!     ----------------------

      DO JROF=KSTART,KPROF
        IF(ALON1.LT.ALON3) THEN
          IF ( PGELAT(JROF).GE.ALAT3.AND.PGELAT(JROF).LE.ALAT1.AND.
     &        (PGELAM(JROF).GE.ALON1.AND.PGELAM(JROF).LE.ALON3) ) THEN
            ZMASK(JROF)=1.0
          ELSE
            ZMASK(JROF)=0.0
          ENDIF
        ELSE
          IF ( PGELAT(JROF).GE.ALAT3.AND.PGELAT(JROF).LE.ALAT1.AND.
     &       ((PGELAM(JROF).GE.ALON1.AND.PGELAM(JROF).LE.2.*RPI).OR.
     &        (PGELAM(JROF).GE.0.0  .AND.PGELAM(JROF).LE.ALON3)) ) THEN
            ZMASK(JROF)=1.0
          ELSE
            ZMASK(JROF)=0.0
          ENDIF
        ENDIF
      ENDDO
      IF(NJROPT.EQ.2) THEN
        DO JROF=KSTART,KPROF
          ZMASK(JROF)=ZMASK(JROF)/PGM(JROF)**2
        ENDDO
      ENDIF

!*    2. Multiply the input field selectively by the mask.
!     ----------------------------------------------------

!      line to select surface pressure
      DO  JL=KSTART,KPROF
        IF(LSELSP) PSPT0(JL)=PSPT0(JL)+ZMASK(JL)*PSPPP(JL)
        PSPPP(JL)=0.0
      ENDDO

!* initialize output vector

      DO JLEV=1,NFLEVG
        DO JL=1,NPROMA
          PUT0(JL,JLEV)=0.0
          PVT0(JL,JLEV)=0.0
          PTT0(JL,JLEV)=0.0
          PQT0(JL,JLEV)=0.0
        ENDDO
      ENDDO

      DO JLEV=MAX(NLEVMIN,1),MIN(NLEVMAX,NFLEVG)
        DO JL=KSTART,KPROF
!        lines to select other parameters
          IF(LSELU) PUT0(JL,JLEV)=PUT0(JL,JLEV)+ZMASK(JL)*PUPP(JL,JLEV)
          IF(LSELV) PVT0(JL,JLEV)=PVT0(JL,JLEV)+ZMASK(JL)*PVPP(JL,JLEV)
          IF(LSELT) PTT0(JL,JLEV)=PTT0(JL,JLEV)+ZMASK(JL)*PTPP(JL,JLEV)
          IF(LSELQ) PQT0(JL,JLEV)=PQT0(JL,JLEV)+ZMASK(JL)*PQPP(JL,JLEV)

          PUPP(JL,JLEV)=0.0
          PVPP(JL,JLEV)=0.0
          PTPP(JL,JLEV)=0.0
          PQPP(JL,JLEV)=0.0
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LCNORGGAD
