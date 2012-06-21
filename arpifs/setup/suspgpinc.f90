      SUBROUTINE SUSPGPINC(PFPDAT,KLEVEL)

!**** *SUSPGPINC*  - Transform spectral q increments and add to gridpoint q

!     Purpose.
!     --------
!                  Transform spectral q increments and add to gridpoint q

!**   Interface.
!     ----------
!        *CALL* *SUSPGPINC(.....)*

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
!        Original : 95-12-19
!        Modified : 96-01-15 M.Hamrud    Change of ZREEQ layout
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument LLPOLE in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA   ,NFGPUA   ,NSPEC    ,LGPUA    ,LGPQ
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LIOGPUA
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)



      REAL PFPDAT(2*NSPEC)
      REAL ZREEQ(NBDYSZ)
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE


!     ------------------------------------------------------------------

!*       1.  CONVERT TO GRIDPOINT SPACE.
!            ---------------------------

      CALL SPEREESM(1,1,PFPDAT,ZREEQ)
      DO JGL=1,NDGL
        ZREEQ(0+NSTAGP(JGL))            = ZREEQ(NLOEN(JGL)+NSTAGP(JGL))
        ZREEQ(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEQ(1+NSTAGP(JGL))
        ZREEQ(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEQ(2+NSTAGP(JGL))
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
          ISTROW  = MAX(1,NSLBCT(1,JJPCT))
          IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
          IST    = NCIST(ISTROW)
          IEND   = NCIEND(IENDROW)
          IPCT   = JJPCT
          LLREAD = .TRUE.
          IF(LLREAD) THEN
            CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &       GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &       IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
          ENDIF
          IPT = 0
          IF (LGPQ) THEN
            ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
            IPT  = IPT +NFLEVG
          ENDIF

!*       2.3   COPY DATA INTO WORKFILE

          IROF = NSTABUF(ISTROW)-1
          DO JGL =ISTROW,IENDROW

!*       2.4   ADD INCREMENTS TO GRIDPOINT Q

            DO JLON=0,NLOEN(JGL)+2
              IROF = IROF+1
              ZQT0(IROF,KLEVEL) = ZQT0(IROF,KLEVEL)+
     &         ZREEQ(JLON+NSTAGP(JGL))
            ENDDO    

          ENDDO    

!*       2.5  WRITE WORK FILE

          CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &     GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &     IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)

        ENDIF


!*       2.9  END OF LOOP OVER PACKETS

      ENDDO    

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPGPINC

