      SUBROUTINE SUGPSPG(PFPDAT,KLEVEL)

!**** *SUGPSPG*  - Initialize some upper air spectral fields from
!                  grid-point file.

!     Purpose.
!     --------
!           Transform the upper air grid-point humidity of the model
!           in spectral to be passed to the minimisation job

!**   Interface.
!     ----------
!        *CALL* *SUGPSPG(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  REESPESM -  grid-point to spectral transform
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Florence Rabier *ECMWF* 

!     Modifications.
!     --------------
!        Original : 95-11-16 : from SUSPGPG
!        Modified : 96-02-02 P. Unden        Change of ZREET etc. layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NPROMA   ,NFGPUA   ,NSPEC    ,LGPUA    ,LGPQ
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LIOGPUA  ,LRPOLE
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)



      REAL PFPDAT(2*NSPEC)
      REAL ZFPDGG(NDLON*(NDGL+2))
      REAL ZREEL(NBDYSZ)
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.  READ UPPER AIR GRIDPOINT WORKFILE.
!            ------------------------------------


!*       1.1  OPEN WORK FILE

      LLPOLE=LRPOLE.AND.NDGSA.LE.0
      IF(LIOGPUA.AND.LGPUA) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
      ENDIF

!*       1.2  READ WORK FILE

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
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &      GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &      IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
          IPT = 0
          IF (LGPQ) THEN
            ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
            IPT  = IPT +NFLEVG
          ENDIF

!*       1.3   COPY DATA INTO LOCAL ARRAY

          IROF = NSTABUF(ISTROW)-1
          DO JGL =ISTROW,IENDROW
            DO JLON=0,NLOEN(JGL)+2
              IROF = IROF+1
              ZREEL(JLON+NSTAGP(JGL)) = ZQT0(IROF,KLEVEL)
            ENDDO    
          ENDDO    
        ENDIF
      ENDDO 

!     ------------------------------------------------------------------

!*       2.  CONVERT TO SPECTRAL SPACE.
!            --------------------------

      DO JGL=1,NDGL
        ZREEL(0+NSTAGP(JGL))            = ZREEL(NLOEN(JGL)+NSTAGP(JGL))
        ZREEL(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEL(1+NSTAGP(JGL))
        ZREEL(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEL(2+NSTAGP(JGL))
      ENDDO    
      CALL REESPESM(1,1,PFPDAT,ZREEL)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGPSPG
