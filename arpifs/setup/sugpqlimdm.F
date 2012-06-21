      SUBROUTINE SUGPQLIMDM

!**** *SUGPQLIMDM*  - Limit gridpoint Q to within 0-1 in relative humidity

!     Purpose.
!     --------
!                  Limit gridpoint Q to within 0-1 in relative humidity

!**   Interface.
!     ----------
!        *CALL* *SUGPQLIMDM(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SPEREESM - spectral to grid-point transform
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Erik Andersson based on SUGPQLIM by Per Unden 
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-07-29
!        Per Unden: 97-03-04 Use Tetens formula with new constants
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDLSM    ,NFLEVG   ,
     &            NPROMA   ,NFGPUA   ,NFLSUR   ,LGPUA
      USE YOMSP    , ONLY : SPT      ,SPSP
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,NGPTOT   ,NBDYSZ
      USE YOMCT0   , ONLY : LIOGPUA  ,LSPRT    ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)



      REAL ZPRSHO(NPROMA,0:NFLEVG)
      REAL ZPRSFO(NPROMA,NFLEVG)
      REAL ZFULLP(0:NDLSM)
      REAL ZT(NPROMA,NFLEVG,(NBDYSZ-1)/NPROMA+1)
      REAL ZPS(NPROMA,(NBDYSZ-1)/NPROMA+1)
      REAL ZQSAT(NPROMA)
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)
#include "fcttrm.h"
#include "fcttre.h"

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE


      IF(.NOT.LMESSP) THEN
        CALL ABOR1(' SUGPQLIMDM CALLED WITH LMESSP=FALSE')
      ENDIF

!     ------------------------------------------------------------------

!*       1.  CONVERT TO GRIDPOINT SPACE.
!            ---------------------------
!     SPECRTSM/DM is normally not called because LSPRT is set false
!     locally inside RDFPINC. Note, SPECRT is not exactly invertible.

      IF(LSPRT) THEN
        IF( LMESSP )THEN
          WRITE(NULOUT,*) ' Calling SPECRTDM(1) in SUGPQLIMDM'
          CALL SPECRTDM(1)
        ELSE
          WRITE(NULOUT,*) ' Calling SPECRTSM(1) in SUGPQLIMDM'
          CALL SPECRTSM(1)
        ENDIF
      ENDIF

      CALL SPEREESM(NFLSUR,NFLEVG,SPT,ZT,.FALSE.)
      CALL SPEREESM(1,1,SPSP,ZPS,.FALSE.)

      IF(LSPRT) THEN
        IF( LMESSP )THEN
          WRITE(NULOUT,*) ' Calling SPECRTDM(0) in SUGPQLIMDM'
          CALL SPECRTDM(0)
        ELSE
          WRITE(NULOUT,*) ' Calling SPECRTSM(0) in SUGPQLIMDM'
          CALL SPECRTSM(0)
        ENDIF
      ENDIF


!     ------------------------------------------------------------------

!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            ------------------------------------


!*       2.1  OPEN WORK FILE

      IF(LIOGPUA.AND.LGPUA) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IPCT=1
      DO JKGLO=1,NGPTOT,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        IST  = 1
        IEND = MIN(NPROMA,NGPTOT-JKGLO+1)

        CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &              GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,
     &              LIOGPUA,IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
        ZQT0 => ZGPUA(1:NPROMA,1:NFLEVG)

!*       3.1   FIND SURFACE PRESSURE

        IF(NLOSP.EQ.1) THEN
          DO JROF=IST,IEND
            ZPRSHO(JROF,NFLEVG)= ZPS(JROF,IBL)
          ENDDO
        ELSE
          DO JROF=IST,IEND
            ZPRSHO(JROF,NFLEVG)= EXP(ZPS(JROF,IBL))
          ENDDO
        ENDIF

!*       3.2   COMPUTE PRESSURES OF ETA LEVELS

        CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

!*       3.4  LIMIT GP Q TO SATURATION VALUE
!*            MAKE SURE GP Q IS POSITIVE
!             This is split in two loops in order to vectorize on Fj

        DO JLEV=1,NFLEVG
          IF(LECMWF) THEN
            DO JROF=IST,IEND
              ZQSAT(JROF)=FOEEWM(ZT(JROF,JLEV,IBL))/ZPRSFO(JROF,JLEV)
              ZQSAT(JROF)=MIN(0.5,ZQSAT(JROF))
              ZQSAT(JROF)=ZQSAT(JROF)/(1.-RETV*ZQSAT(JROF))
            ENDDO
          ELSE
            DO JROF=IST,IEND
              ZESOP=ES(ZT(JROF,JLEV,IBL))/ZPRSFO(JROF,JLEV)
              ZQSAT(JROF)=FOQS(ZESOP)
            ENDDO
          ENDIF
          DO JROF=IST,IEND
            ZQT0(JROF,JLEV) = MIN( ZQT0(JROF,JLEV) , ZQSAT(JROF) )
            ZQT0(JROF,JLEV) = MAX( ZQT0(JROF,JLEV) , 0. )
          ENDDO
        ENDDO

!*       3.5  WRITE WORK FILE

        CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &              GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,
     &              LIOGPUA,IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGPQLIMDM
