      SUBROUTINE SUGRIDUG1

!**** *SUGRIDUG1*  - Initialize the upper air grid-point fields using
!                    artificial data

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           using artificial data

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUG1

!        Explicit arguments :
!        ------------------

!        Implicit arguments :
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
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-09-22 
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA   ,NFGPUA   ,NSMAX    ,NSPEC2   ,NUMP     ,
     &            LGPUA    ,LGPQ     ,LGPL     ,LGPI     ,LGPA     ,
     &            LGPO3
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LIOGPUA  ,LMESSP
      USE YOMCT3   , ONLY : LGPQINSP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMLAP   , ONLY : NASM0    ,MYMS

      IMPLICIT LOGICAL (L)



      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)
      REAL,POINTER :: ZLT0 (:,:)
      REAL,POINTER :: ZIT0 (:,:)
      REAL,POINTER :: ZAT0 (:,:)
      REAL,POINTER :: ZO3T0 (:,:)
      REAL,ALLOCATABLE :: ZZQT0(:,:)
      REAL,ALLOCATABLE :: ZZLT0(:,:)
      REAL,ALLOCATABLE :: ZZIT0(:,:)
      REAL,ALLOCATABLE :: ZZAT0(:,:)
      REAL,ALLOCATABLE :: ZZO3T0(:,:)
      REAL,ALLOCATABLE :: ZSPQ(:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
      END INTERFACE

!     ------------------------------------------------------------------


      LLINIT0=.TRUE.
      IPT=0
      IF( LGPQ )THEN
        ALLOCATE (ZZQT0(NBDYSZ,NFLEVG))
        ALLOCATE (ZSPQ(NSPEC2))
        ZSPQ(:)=0.
        ZZQT0(:,:)=0.
        ZQMIN= 0.25E-5
        ZQMAX= 0.01
        DO JLEV=1,NFLEVG
          DO JMLOC=1,NUMP
            IM = MYMS(JMLOC)
            DO JN=IM,NSMAX
              ISP = NASM0(IM)+(JN-IM)*2
              ZSPQ(ISP)=1.E-09 * IM * JN * JLEV
     &                         / ( REAL(NSMAX*NSMAX) * REAL(NFLEVG) )
              IF (IM .NE. 0) THEN
                ZSPQ(ISP+1)=0.
              ENDIF
            ENDDO
          ENDDO
          IF (NUMP.GT.0 .AND. MYMS(1).EQ.0) THEN
            ZSPQ(NASM0(0))=ZQMIN+ (ZQMAX-ZQMIN)*
     &        MAX(0.,REAL(2*JLEV)/REAL(NFLEVG)-1.)
          ENDIF
          CALL SPEREESM(1,1,ZSPQ,ZZQT0(1,JLEV))
        ENDDO
        DEALLOCATE(ZSPQ)
        ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPL )THEN
        ALLOCATE  (ZZLT0(NBDYSZ,NFLEVG))
        ZZLT0(:,:)=0.0
        ZLT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPI )THEN
        ALLOCATE (ZZIT0(NBDYSZ,NFLEVG))
        ZZIT0(:,:)=0.0
        ZIT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPA )THEN
        ALLOCATE (ZZAT0(NBDYSZ,NFLEVG))
        ZZAT0(:,:)=0.0
        ZAT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPO3 )THEN
        ALLOCATE (ZZO3T0(NBDYSZ,NFLEVG))
        ZZO3T0(:,:)=0.0
        ZO3T0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF


!     ------------------------------------------------------------------

!*       ADD TO UPPER AIR GRIDPOINT WORKFILE.
!        ------------------------------------



      IF( LGPUA )THEN

!**************************
        IF( .NOT.LMESSP )THEN
!**************************

          IF(LIOGPUA) THEN
            IMAXRECS=NDGEN-NDGSA+1
            IREADS=0
            IDUM=1
            CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
            CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
          ENDIF

!*       READ WORK FILE
          CALL TSKVAL(ITASK,IGPTSK)
          DO JJPCT=NDGSA,NSLBR
            IF (NSLBCT(3,JJPCT) .EQ. 1 ) THEN
              ISTROW  = MAX(1,NSLBCT(1,JJPCT))
              IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
              IST    = NCIST(ISTROW)
              IEND   = NCIEND(IENDROW)
              IPCT   = JJPCT
              CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &          GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &          IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
              IF (LLINIT0) THEN
                DO JLEV=1,NFLEVG
                  DO JROF=IST,IEND
                    IF(LGPQ.AND..NOT.LGPQINSP ) THEN
                      ZQT0(JROF,JLEV) = 0.0
                    ENDIF   
                    IF(LGPL ) THEN
                      ZLT0(JROF,JLEV) = 0.0
                    ENDIF   
                    IF(LGPI ) THEN
                      ZIT0(JROF,JLEV) = 0.0
                    ENDIF   
                    IF(LGPA) THEN
                      ZAT0(JROF,JLEV) = 0.0
                    ENDIF
                    IF(LGPO3) THEN
                      ZO3T0(JROF,JLEV) = 0.0
                    ENDIF
                  ENDDO
                ENDDO
              ENDIF

!*       COPY DATA INTO WORKFILE
              DO JLEV=1,NFLEVG
                IROF = NSTABUF(ISTROW)-1
                DO JGL =ISTROW,IENDROW
!OCL NOALIAS
                  DO JLON=0,NLOEN(JGL)+2
                    IROF = IROF+1
                    IF(LGPQ) THEN
                      ZQT0(IROF,JLEV) = ZZQT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LGPL) THEN   
                      ZLT0(IROF,JLEV) = ZZLT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LGPI) THEN   
                      ZIT0(IROF,JLEV) = ZZIT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LGPA) THEN   
                      ZAT0(IROF,JLEV) = ZZAT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LGPO3) THEN   
                      ZO3T0(IROF,JLEV)= ZZO3T0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF   
                  ENDDO
                ENDDO
              ENDDO

              CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &          GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &          IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)

            ENDIF

          ENDDO

!**************************
        ELSE
!**************************

          DO JSTGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IPCT=1
            ISTC=1
            IENDC=ICEND
            CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &        GPUABUF,NLENGUB,NSTAGUB(IPCT),JSTGLO,
     &        LIOGPUA,ISTC,IENDC,NPCKFGU,NEXPBGU,ZGPUA)
            DO JLEV=1,NFLEVG
!OCL NOALIAS
              DO J=ISTC,IENDC
                IF (LLINIT0) THEN
                  IF( LGPQ.AND..NOT.LGPQINSP )THEN
                    ZQT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPL )THEN
                    ZLT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPI )THEN
                    ZIT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPA )THEN
                    ZAT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPO3 )THEN
                    ZO3T0(J,JLEV)=0.0
                  ENDIF
                ENDIF
                IF( LGPQ )THEN
                  ZQT0(J,JLEV)=ZZQT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LGPL )THEN
                  ZLT0(J,JLEV)=ZZLT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LGPI )THEN
                  ZIT0(J,JLEV)=ZZIT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LGPA )THEN
                  ZAT0(J,JLEV)=ZZAT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LGPO3 )THEN
                  ZO3T0(J,JLEV)=ZZO3T0(JSTGLO+J-1,JLEV)
                ENDIF
              ENDDO
            ENDDO
            CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &        GPUABUF,NLENGUB,NSTAGUB(IPCT),JSTGLO,
     &        LIOGPUA,ISTC,IENDC,NPCKFGU,NEXPBGU,ZGPUA)
          ENDDO

!**************************
        ENDIF
!**************************

        IF (ALLOCATED(ZZQT0)) DEALLOCATE (ZZQT0)
        IF (ALLOCATED(ZZLT0)) DEALLOCATE (ZZLT0)
        IF (ALLOCATED(ZZIT0)) DEALLOCATE (ZZIT0)
        IF (ALLOCATED(ZZAT0)) DEALLOCATE (ZZAT0)
        IF (ALLOCATED(ZZO3T0)) DEALLOCATE (ZZO3T0)
  
        WRITE(NULOUT,'(A,A)') ' SUGRIDUG1 : STATISTICS FOR ALL ',
     &      'GPUABUF FIELDS'
        IPT=1
        IF( LGPQ )THEN
          WRITE(NULOUT,'(A)') ' SPECIFIC HUMIDITY '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPL )THEN
          WRITE(NULOUT,'(A)') ' LIQUID WATER '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPI )THEN
          WRITE(NULOUT,'(A)') ' ICE WATER '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPA )THEN
          WRITE(NULOUT,'(A)') ' CLOUD FRACTION '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPO3 )THEN
          WRITE(NULOUT,'(A)') ' OZONE '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDUG1
