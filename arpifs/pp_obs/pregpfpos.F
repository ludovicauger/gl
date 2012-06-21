      SUBROUTINE PREGPFPOS (LDBEFORE,LDPHY,LDXFU,LDCFU)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LIOGPP   ,LIOCFU   ,LIOXFU   ,LARPEGEF ,
     &            LIOSSU   ,LIOSCF   ,LIOSXF   ,LALLOPR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP  ,NIOCFU   ,NBLIOCF  ,NIOBFCF  ,NPCKFCF  ,
     &            NEXPBCF  ,NIOXFU   ,NBLIOXF  ,NIOBFXF  ,NPCKFXF  ,
     &            NEXPBXF  ,NIOSSU   ,NIOSCF   ,NIOSXF
      USE YOMDPHY  , ONLY : NGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMCFU   , ONLY : NFDCFU
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMXFU   , ONLY : NFDXFU
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMGPSK  , ONLY : GPSSUBUF ,GPSCFBUF ,GPSXFBUF
      USE YOMPHYDS , ONLY : NMAXGCOD ,NFLDPTP

#ifdef DOC

!**** *PREGPFPOS*  - Prepare Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        To save model gp data and pack current data before go post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *PREGPFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDBEFORE: .TRUE.  = operation to be performed BEFORE post-processing
!                   : .FALSE. = operation to be performed AFTER  post-processing
!           LDPHY   : Post-processing on physical fields activated
!           LDXFU   : Post-processing on instantaneous fluxes activated
!           LDCFU   : Post-processing on cumulated fluxes activated

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-01-28 by R. El Khatib (from gridfpos)
!     ------------------------------------------------------------------
#endif

      LOGICAL, INTENT(IN) :: LDBEFORE, LDPHY, LDXFU, LDCFU

      INTEGER IFLDPTC(NFDCFU), IFLDPTX(NFDXFU), IFLDPTS(NGP)
      LOGICAL LLAFTER


!*       1. BEFORE POST-PROCESSING
!           ----------------------

!        1.1 Save & pack physical fields

      IF (LDPHY.AND.LDBEFORE) THEN
        IF (.NOT.LIOSSU.AND.NGP.GT.0.AND..NOT.ALLOCATED(GPSSUBUF)) THEN
          ALLOCATE(GPSSUBUF(NLENGPPB))
          IF (LALLOPR) THEN
            WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 
     &      'GPSSUBUF ',SIZE(GPSSUBUF),SHAPE(GPSSUBUF)
          ENDIF
        ENDIF
        CALL CPGRIDF(NIOSSU,NIOGPP,NGP,GPPBUF,GPSSUBUF,NLENGPPB,
     &   NSTAGPPB,LIOGPP,LIOSSU,NPCKFGP,NEXPBGP)     
        IF (LARPEGEF) THEN
          CALL PKGRIDA(NGP,NMAXGCOD,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &     GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,NPCKFGP,NEXPBGP)
        ELSE
          CALL PKGRIDG(NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,
     &     NLENGPPB,NSTAGPPB,IFLDPTS,NPCKFGP,NEXPBGP)
        ENDIF 
      ENDIF    

!        1.2 Save & pack instantaneous fluxes

      IF (LDXFU.AND.LDBEFORE) THEN
        IF(.NOT.LIOSXF.AND.NFDXFU.GT.0.AND..NOT.ALLOCATED(GPSXFBUF))THEN
          ALLOCATE(GPSXFBUF(NLENXFUB))
          IF (LALLOPR) THEN
            WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)')
     &      'GPSXFBUF ',SIZE(GPSXFBUF),SHAPE(GPSXFBUF)
          ENDIF
        ENDIF
        CALL CPGRIDF(NIOSXF,NIOXFU,NFDXFU,XFUBUF,GPSXFBUF,NLENXFUB,
     &   NSTAXFUB,LIOXFU,LIOSXF,NPCKFXF,NEXPBXF)      
        DO JF=1,NFDXFU
          IFLDPTX(JF)=JF
        ENDDO
        IF (LARPEGEF) THEN
          CALL PKGRIDA(NFDXFU,NFDXFU,NIOXFU,NIOBFXF,NBLIOXF,LIOXFU,
     &     XFUBUF,NLENXFUB,NSTAXFUB,IFLDPTX,NPCKFXF,NEXPBXF)
        ELSE
          CALL PKGRIDG(NFDXFU,NIOXFU,NIOBFXF,NBLIOXF,LIOXFU,XFUBUF,
     &     NLENXFUB,NSTAXFUB,IFLDPTX,NPCKFXF,NEXPBXF)
        ENDIF 
      ENDIF    

!        1.3 Save & pack cumulated fluxes

      IF (LDCFU.AND.LDBEFORE) THEN
        IF(.NOT.LIOSCF.AND.NFDCFU.GT.0.AND..NOT.ALLOCATED(GPSCFBUF))THEN
          ALLOCATE(GPSCFBUF(NLENGFUB))
          IF (LALLOPR) THEN
            WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)')
     &      'GPSCFBUF ',SIZE(GPSCFBUF),SHAPE(GPSCFBUF)
          ENDIF
        ENDIF
        CALL CPGRIDF(NIOSCF,NIOCFU,NFDCFU,GFUBUF,GPSCFBUF,NLENGFUB,
     &   NSTAGFUB,LIOCFU,LIOSCF,NPCKFCF,NEXPBCF)      
        DO JF=1,NFDCFU
          IFLDPTC(JF)=JF
        ENDDO
        IF (LARPEGEF) THEN
          CALL PKGRIDA(NFDCFU,NFDCFU,NIOCFU,NIOBFCF,NBLIOCF,LIOCFU,
     &     GFUBUF,NLENGFUB,NSTAGFUB,IFLDPTC,NPCKFCF,NEXPBCF)
        ELSE
          CALL PKGRIDG(NFDCFU,NIOCFU,NIOBFCF,NBLIOCF,LIOCFU,GFUBUF,
     &     NLENGFUB,NSTAGFUB,IFLDPTC,NPCKFCF,NEXPBCF)
        ENDIF 
      ENDIF    


!*       2. AFTER POST-PROCESSING
!           ---------------------


      LLAFTER=.NOT.LDBEFORE

!        1.2 Recover physical fields

      IF (LDPHY.AND.LLAFTER) THEN
        CALL CPGRIDF(NIOGPP,NIOSSU,NGP,GPSSUBUF,GPPBUF,NLENGPPB,
     &   NSTAGPPB,LIOSSU,LIOGPP,NPCKFGP,NEXPBGP)      
        IF (.NOT.LIOSSU.AND.NGP.GT.0.AND.ALLOCATED(GPSSUBUF) ) THEN
          DEALLOCATE(GPSSUBUF)
          IF (LALLOPR) THEN
            WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')')
     &      'GPSSUBUF '
          ENDIF
        ENDIF
      ENDIF    

!        1.2 Recover instantaneous fluxes 

      IF (LDXFU.AND.LLAFTER) THEN
        CALL CPGRIDF(NIOXFU,NIOSXF,NFDXFU,GPSXFBUF,XFUBUF,
     &   NLENXFUB,NSTAXFUB,LIOSXF,LIOXFU,NPCKFXF,NEXPBXF)      
        IF (.NOT.LIOSXF.AND.NFDXFU.GT.0.AND.ALLOCATED(GPSXFBUF) ) THEN
          DEALLOCATE(GPSXFBUF)
          IF (LALLOPR) THEN
            WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')') 
     &      'GPSXFBUF '
          ENDIF
        ENDIF
      ENDIF    

!        1.3 Recover cumulated fluxes 

      IF (LDCFU.AND.LLAFTER) THEN
        CALL CPGRIDF(NIOCFU,NIOSCF,NFDCFU,GPSCFBUF,GFUBUF,
     &   NLENGFUB,NSTAGFUB,LIOSCF,LIOCFU,NPCKFCF,NEXPBCF)      
        IF (.NOT.LIOSCF.AND.NFDCFU.GT.0.AND.ALLOCATED(GPSCFBUF) ) THEN
          DEALLOCATE(GPSCFBUF)
          IF (LALLOPR) THEN
            WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')') 
     &      'GPSCFBUF '
          ENDIF
        ENDIF 
      ENDIF   


! ---------------------------------------------------------------------
      RETURN
      END SUBROUTINE PREGPFPOS
