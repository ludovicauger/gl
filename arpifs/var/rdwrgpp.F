      SUBROUTINE RDWRGPP

!**** *RDWRGPP*  - reads in and writes out grid-point fields to be used
!                  in the trajectory

!     Purpose.
!     --------
!     Read in and write out the trajectory (grid-points)

!**   Interface.
!     ----------
!        *CALL* *RDWRGPP


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Florence Rabier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-12-01
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LIOGPP   ,LIOGP5   ,LRPOLE
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,NGP5     ,
     &            NPH0     ,NPH5
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP  ,NIOGP5   ,NPCKFGP5 ,NEXPBGP5
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE PTRGP5   , ONLY : MGP5
      USE PTRGPD5  , ONLY : MGPD5
      USE PTRGP0   , ONLY : MGP0
      USE PTRGPD   , ONLY : MGPD

      IMPLICIT LOGICAL(L)

      REAL ZGP(NPROMA,NGP)
      REAL ZGP5(NPROMA,NGP5)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    COPY SURFACE FIELDS
!              -------------------

      IF(NPH0.NE.0 .AND. NPH5.NE.0) THEN

!*       1.1   PREPARE FOR DOING IO ON WORK FILES

        IF(LIOGPP) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
          CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
        ENDIF
        IF(LIOGP5) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOGP5,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
          CALL MIOSREC(NIOGP5,IREADS,0,IMAXRECS,0,0)
        ENDIF

!*       1.2  LOOP OVER PACKETS

        LLPOLE = LRPOLE.AND.NDGSA.LT.0
        DO JJPCT=NDGSA,NSLBR
          IF(NSLBCT(3,JJPCT).EQ.1) THEN
            IPCT = JJPCT
            IGL1 = NSLBCT(1,IPCT)
            IGL2 = NSLBCT(2,IPCT)
            IF(LLPOLE) THEN
              IGLST = MAX(0,IGL1)
              IGLEN = MIN(NDGL+1,IGL2)
            ELSE
              IGLST = MAX(1,IGL1)
              IGLEN = MIN(NDGL,IGL2)
            ENDIF
            IST  = NCIST(IGLST)
            IEND = NCIEND(IGLEN)

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &                  GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &                  IST,IEND,NPCKFGP,NEXPBGP,ZGP)

            DO JF=1,NGPP
              DO JROF=IST,IEND
                ZGP5(JROF,JF+MGP5-1) = ZGP(JROF,JF+MGP0-1)
              ENDDO
            ENDDO     

            DO JF=1,NVPD
              DO JROF=IST,IEND
                ZGP5(JROF,JF+MGPD5-1) = ZGP(JROF,JF+MGPD-1)
              ENDDO
            ENDDO     

            CALL SC2WRG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,
     &                  GP5BUF,NLENGP5B,NSTAGP5B(IPCT),1,LIOGP5,
     &                  IST,IEND,NPCKFGP5,NEXPBGP5,ZGP5)
          ENDIF
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDWRGPP
