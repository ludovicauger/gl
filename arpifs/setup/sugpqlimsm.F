      SUBROUTINE SUGPQLIMSM(PFTDAT,PSPSP,KLEVEL)

!**** *SUGPQLIMSM*  - Limit gridpoint Q to within 0-1 in relative humidity

!     Purpose.
!     --------
!                  Limit gridpoint Q to within 0-1 in relative humidity

!**   Interface.
!     ----------
!        *CALL* *SUGPQLIMSM(.....)*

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
!        Per Unden 
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-12-11
!     M.Hamrud    96-01-15 Change of ZREET etc. layout
!     L.Isaksen   96-07-07 Adapted for Message Passing
!     E.Andersson 96-07-29 Separate LMESSP subroutine SUGPQLIMDM
!     Per Unden   97-03-04 Use Tetens formula with new constants
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSM    ,
     &            NFLEVG   ,NPROMA   ,NFGPUA   ,NSPEC2   ,LGPUA
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMCT0   , ONLY : LIOGPUA  ,LRPOLE   ,LSPRT    ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)



      REAL PFTDAT(NSPEC2), PSPSP(NSPEC2)
      REAL ZPRSHO(NPROMA,0:NFLEVG)
      REAL ZPRSFO(NPROMA,NFLEVG)
      REAL ZFULLP(0:NDLSM)
      REAL ZREET(NBDYSZ)
      REAL ZREEP(NBDYSZ)
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)
#include "fcttrm.h"
#include "fcttre.h"

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE


      IF(LMESSP) THEN
        CALL ABOR1(' SUGPQLIMSM called with LMESSP=TRUE')
      ENDIF
!     ------------------------------------------------------------------

!*       1.  RE-ORDER AND CONVERT TO GRIDPOINT SPACE.
!            ----------------------------------------

      LLPOLE=LRPOLE.AND.NDGSA.LE.0

      CALL SPEREESM(1,1,PFTDAT,ZREET,LLPOLE)
      CALL SPEREESM(1,1,PSPSP,ZREEP,LLPOLE)

!OCL NOVREC
      DO JGL=1,NDGL
        ZREET(0+NSTAGP(JGL))           = ZREET(NLOEN(JGL)+NSTAGP(JGL))
        ZREET(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREET(1+NSTAGP(JGL))
        ZREET(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREET(2+NSTAGP(JGL))
      ENDDO    

!OCL NOVREC
      DO JGL=1,NDGL
        ZREEP(0+NSTAGP(JGL))           = ZREEP(NLOEN(JGL)+NSTAGP(JGL))
        ZREEP(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEP(1+NSTAGP(JGL))
        ZREEP(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEP(2+NSTAGP(JGL))
      ENDDO    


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

!*       2.2  READ WORK FILE

      DO JJPCT=NDGSA,NSLBR
        IF (NSLBCT(3,JJPCT) .EQ. 1 .AND. LGPUA) THEN
          IF(LLPOLE) THEN
            ISTROW  = MAX(0,NSLBCT(1,JJPCT))
            IENDROW = MIN(NDGL+1,NSLBCT(2,JJPCT))
          ELSE
            ISTROW  = MAX(1,NSLBCT(1,JJPCT))
            IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
          ENDIF
          IST    = NCIST(ISTROW)
          IEND   = NCIEND(IENDROW)
          IPCT   = JJPCT
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &                GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &                IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
          ZQT0 => ZGPUA(1:NPROMA,1:NFLEVG)

!*       2.3   COPY DATA INTO WORKFILE
!              ENSURE Q IS POSITIVE
!              LIMIT RELATIVE HUMIDITY TO 1.0

          IROF = NSTABUF(ISTROW)-1
          DO JGL =ISTROW,IENDROW


!*       2.4   FIND SURFACE PRESSURE

            IF(NLOSP.EQ.1) THEN
              DO JLON=1,NLOEN(JGL)
                ZPRSHO(JLON,NFLEVG)= ZREEP(JLON+NSTAGP(JGL)) 
              ENDDO
            ELSE
              DO JLON=1,NLOEN(JGL)
                ZPRSHO(JLON,NFLEVG)= EXP(ZREEP(JLON+NSTAGP(JGL)))
              ENDDO
            ENDIF

!*       2.5   COMPUTE PRESSURES OF ETA LEVELS

            ILON = NLOEN(JGL)
            CALL GPPRE(NPROMA,1,ILON,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)
            DO JLON=1,NLOEN(JGL)
              ZFULLP(JLON)=ZPRSFO(JLON,KLEVEL)
            ENDDO
            ZFULLP(0)=ZPRSFO(NLOEN(JGL),KLEVEL)
            ZFULLP(NLOEN(JGL)+1)=ZPRSFO(1,KLEVEL)
            ZFULLP(NLOEN(JGL)+2)=ZPRSFO(2,KLEVEL)

!*       2.7  LIMIT GP Q TO SATURATION VALUE
!*            MAKE SURE GP Q IS POSITIVE

            IF(LECMWF) THEN
              DO JLON=0,NLOEN(JGL)+2
                IROF = IROF+1
                IF(LSPRT) THEN
                  ZT=ZREET(JLON+NSTAGP(JGL))/
     &              ( 1. + RETV*ZQT0(IROF,KLEVEL) )
                ELSE
                  ZT=ZREET(JLON+NSTAGP(JGL))
                ENDIF
                ZQSAT=FOEEWM(ZT)/ZFULLP(JLON)
                ZQSAT=MIN(0.5,ZQSAT)
                ZQSAT=ZQSAT/(1.-RETV*ZQSAT)
                ZQT0(IROF,KLEVEL) = MIN( ZQT0(IROF,KLEVEL) , ZQSAT )
                ZQT0(IROF,KLEVEL) = MAX( ZQT0(IROF,KLEVEL) , 0. )
              ENDDO
            ELSE
              DO JLON=0,NLOEN(JGL)+2
                IROF = IROF+1
                IF(LSPRT) THEN
                  ZT=ZREET(JLON+NSTAGP(JGL))/
     &              ( 1. + RETV*ZQT0(IROF,KLEVEL) )
                ELSE
                  ZT=ZREET(JLON+NSTAGP(JGL))
                ENDIF
                ZESOP=ES(ZT)/ZFULLP(JLON)
                ZQSAT=FOQS(ZESOP)
                ZQT0(IROF,KLEVEL) = MIN( ZQT0(IROF,KLEVEL) , ZQSAT )
                ZQT0(IROF,KLEVEL) = MAX( ZQT0(IROF,KLEVEL) , 0. )
              ENDDO
            ENDIF

          ENDDO    

!*       2.8  WRITE WORK FILE

          CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &                GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &                IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)

        ENDIF

!*       2.9  END OF LOOP OVER PACKETS

      ENDDO    

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGPQLIMSM
