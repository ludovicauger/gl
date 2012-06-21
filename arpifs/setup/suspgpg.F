      SUBROUTINE SUSPGPG(PFPDAT,KPARAM,KLEVEL,LDFCALL)

!**** *SUSPGPG*  - Initialize some upper air gridpoint fields from
!                  spectral GRIB.

!     Purpose.
!     --------
!           Initialize the some upper air gridpoint fields of the model
!           from spectral GRIB file(s)

!**   Interface.
!     ----------
!        *CALL* *SUSPGPG(.....)*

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
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-06-13
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NPROMA   ,NFGPUA   ,NSPEC    ,LGPUA    ,LGPQ
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMCT0   , ONLY : LIOGPUA  ,LRPOLE   ,LMESSP
      USE YOMCT3   , ONLY : LGPQINSP
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMGRB   , ONLY : NGRBQ
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)



      REAL PFPDAT(2*NSPEC)
      REAL ZFPDGG(NDLON*(NDGL+2))
      REAL ZREEL(NBDYSZ)
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.  CONVERT TO GRIDPOINT SPACE.
!            ---------------------------

      LLPOLE=LRPOLE.AND.NDGSA.LE.0
      CALL SPEREESM(1,1,PFPDAT,ZREEL,LLPOLE)

      IF( .NOT.LMESSP )THEN

        DO JGL=1,NDGL
          ZREEL(0+NSTAGP(JGL)) = ZREEL(NLOEN(JGL)+NSTAGP(JGL))
          ZREEL(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEL(1+NSTAGP(JGL))
          ZREEL(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEL(2+NSTAGP(JGL))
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
            IF (LLPOLE) THEN
              ISTROW  = MAX(0,NSLBCT(1,JJPCT))
              IENDROW = MIN(NDGL+1,NSLBCT(2,JJPCT))
            ELSE
              ISTROW  = MAX(1,NSLBCT(1,JJPCT))
              IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
            ENDIF
            IST    = NCIST(ISTROW)
            IEND   = NCIEND(IENDROW)
            IPCT   = JJPCT
            LLREAD = .NOT.LDFCALL
            LLWRITE=.FALSE.
            IF(LLREAD) THEN
              CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &         GPUABUF,NLENGUB,NSTAGUB(IPCT),LIOGPUA,
     &         IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
            ENDIF
            IPT = 0
            IF (LGPQ) THEN
              ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
              IPT  = IPT +NFLEVG
            ENDIF

!*       2.3   COPY DATA INTO WORKFILE

            IF(KPARAM.EQ.NGRBQ) THEN
              IROF = NSTABUF(ISTROW)-1
              DO JGL =ISTROW,IENDROW
                DO JLON=0,NLOEN(JGL)+2
                  IROF = IROF+1
                  ZQT0(IROF,KLEVEL) = ZREEL(JLON+NSTAGP(JGL))
                ENDDO    
              ENDDO    
              LLWRITE=.TRUE.
            ENDIF

!*       2.4  WRITE WORK FILE

            IF( LLWRITE )THEN
              CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &          GPUABUF,NLENGUB,NSTAGUB(IPCT),LIOGPUA,
     &          IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
            ENDIF

          ENDIF


!*       2.5  END OF LOOP OVER PACKETS
        ENDDO    

      ELSE

        IPCT=1
        DO JKGLO=1,NGPTOT,NPROMA

!*       2.2  READ WORK FILE

          IST =1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          LLREAD = .NOT.LDFCALL
          LLWRITE=.FALSE.
          IF(LLREAD) THEN
            CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &        ,GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,LIOGPUA
     &        ,IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
          ENDIF
          IPT = 0
          IF (LGPQ) THEN
            ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
            IPT  = IPT +NFLEVG
          ENDIF

!*       2.3   COPY DATA INTO WORKFILE

          IF(KPARAM.EQ.NGRBQ) THEN
            DO JL=IST,IEND
              ZQT0(JL,KLEVEL) = ZREEL(JKGLO+JL-1)
            ENDDO
            LLWRITE=.TRUE.
          ENDIF

!*       2.4  WRITE WORK FILE

          IF( LLWRITE )THEN
            CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &        GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JKGLO-1)*NFGPUA,LIOGPUA,
     &        IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
          ENDIF

        ENDDO

      ENDIF

      IF(KPARAM.EQ.NGRBQ) THEN
        LGPQINSP = .TRUE.
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPGPG

