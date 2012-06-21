      SUBROUTINE GRIDFPOS (LDCFU,LDPHYX,LDRQCFU,LDRQPHYX,
     &                     KFLDCFU,KFLDPHY,KFLDXFU,LDLAG)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LFPART2  ,NSTOP    ,LIOGPP   ,LIOCFU   ,
     &            LIOXFU   ,LARPEGEF ,LIOSSU   ,LIOSCF   ,
     &            LIOSXF   ,LALLOPR
      USE YOMDIM   , ONLY : NFPPHYB
      USE YOMDPHY  , ONLY : NGP      ,NCSS
      USE YOMFPC   , ONLY : WSXI     ,WDXI     ,WSXO     ,WDXO     ,
     &            WCXO     ,LTRACEFP
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF
      USE YOEPHY   , ONLY : LEPHYS
      USE PTRGP0   , ONLY : MSOILB0  ,MQLINU0  ,MWRENU0
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP  ,NIOCFU   ,NBLIOCF  ,NIOBFCF  ,NPCKFCF  ,
     &            NEXPBCF  ,NIOXFU   ,NBLIOXF  ,NIOBFXF  ,NPCKFXF  ,
     &            NEXPBXF  ,NIOSSU   ,NIOSCF   ,NIOSXF
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMCFU   , ONLY : NFDCFU
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMXFU   , ONLY : NFDXFU
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMGPSK  , ONLY : GPSSUBUF ,GPSCFBUF ,GPSXFBUF
      USE YOMSP    , ONLY : SPA3

#ifdef DOC

!**** *GRIDFPOS*  - Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        Performs horizontal post-processing on physical fields and
!        fluxes

!**   INTERFACE.
!     ----------
!       *CALL* *GRIDFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDCFU   : Post-processing on cumulated fluxes
!           LDPHYX  : Post-processing on physical fields or instantaneous fluxes
!           LDLAG   : Post-processing physics fields if called in lagged mode
!           LDRQCFU : cumulated fluxes activated
!           LDRQPHYX: Physics or instantaneous fluxes activated
!           KFLDCFU : Number of cumulated fluxes to be post-processed
!           KFLDPHY : Number of physical fields to be post-processed
!           KFLDXFU : Number of instantaneous fluxes to be post-processed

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
!        ORIGINAL : 94-04-08
!        Modified : 95-07-24 by R. El Khatib (off-line reproductibility)
!        Modified : 95-10-30 by M.Hamrud (Changed CLCONF format)
!        Modified : 95-11-21 by R. El Khatib (buffers for off-line reproductibility)
!        Modified : 96-07-19 by R. El Khatib (clean up call to maxgpfv)
!        Modified : 96-08-06 by R. El Khatib (preprocessing of precipitation fields)
!        Modified : K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-08-15 by N. Wedi (LDLAG)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*9 CLCONF
      INTEGER IFLDPTC(NFDCFU), IFLDPTX(NFDXFU),IFLDPTS(NGP)

      LLPHY=(KFLDPHY.GT.0).AND.LDPHYX
      LLXFU=(KFLDXFU.GT.0).AND.LDRQPHYX.AND.LDPHYX
      LLCFU=(KFLDCFU.GT.0).AND.LDRQCFU.AND.LDCFU

      IF (LLPHY.OR.LLXFU.OR.LLCFU) THEN


!*       1. SAVE MODEL GRID-POINT DATA AND PACK CURRENT DATA 
!           ------------------------------------------------

        IF (NSTOP.GT.0.AND..NOT.LFPART2) THEN

!     *        4.3  SAFE-KEEPING GP FIELDS BEFORE POST-PROCESSING

          IF (.NOT.LIOSSU.AND.NGP.GT.0.AND.
     &         .NOT.ALLOCATED(GPSSUBUF) ) THEN
            ALLOCATE(GPSSUBUF(NLENGPPB))
            WRITE(NULOUT,9990) 
     &           'GPSSUBUF ',SIZE(GPSSUBUF ),SHAPE(GPSSUBUF )
          ENDIF
          CALL CPGRIDF(NIOSSU,NIOGPP,NGP,GPPBUF,GPSSUBUF,NLENGPPB,
     &         NSTAGPPB,LIOGPP,LIOSSU,NPCKFGP,NEXPBGP)     
          DO JF=1,NGP
            IFLDPTS(JF)=JF
          ENDDO
          IF (LARPEGEF) THEN
            CALL PKGRIDA(NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,
     &           NLENGPPB,NSTAGPPB,IFLDPTS,NPCKFGP,NEXPBGP)
          ELSE
            CALL PKGRIDG(NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,
     &           NLENGPPB,NSTAGPPB,IFLDPTS,NPCKFGP,NEXPBGP)
          ENDIF 
          IF (LLXFU) THEN
            IF (.NOT.LIOSXF.AND.NFDXFU.GT.0.AND.
     &           .NOT.ALLOCATED(GPSXFBUF) ) THEN
              ALLOCATE(GPSXFBUF(NLENXFUB))
              WRITE(NULOUT,9990)
     &             'GPSXFBUF ',SIZE(GPSXFBUF ),SHAPE(GPSXFBUF )
            ENDIF
            CALL CPGRIDF(NIOSXF,NIOXFU,NFDXFU,XFUBUF,GPSXFBUF,
     &           NLENXFUB,NSTAXFUB,LIOXFU,LIOSXF,NPCKFXF,
     &           NEXPBXF)      
            DO JF=1,NFDXFU
              IFLDPTX(JF)=JF
            ENDDO
            IF (LARPEGEF) THEN
              CALL PKGRIDA(NFDXFU,NIOXFU,NIOBFXF,NBLIOXF,LIOXFU,
     &             XFUBUF,NLENXFUB,NSTAXFUB,IFLDPTX,
     &             NPCKFXF,NEXPBXF)
            ELSE
              CALL PKGRIDG(NFDXFU,NIOXFU,NIOBFXF,NBLIOXF,LIOXFU,
     &             XFUBUF,NLENXFUB,NSTAXFUB,IFLDPTX,
     &             NPCKFXF,NEXPBXF)
            ENDIF 
          ENDIF    
          IF (LLCFU) THEN
            IF (.NOT.LIOSCF.AND.NFDCFU.GT.0.AND.
     &           .NOT.ALLOCATED(GPSCFBUF) ) THEN
              ALLOCATE(GPSCFBUF(NLENGFUB))
              WRITE(NULOUT,9990)
     &             'GPSCFBUF ',SIZE(GPSCFBUF ),SHAPE(GPSCFBUF )
            ENDIF
            CALL CPGRIDF(NIOSCF,NIOCFU,NFDCFU,GFUBUF,GPSCFBUF,
     &           NLENGFUB,NSTAGFUB,LIOCFU,LIOSCF,NPCKFCF,
     &           NEXPBCF)      
            DO JF=1,NFDCFU
              IFLDPTC(JF)=JF
            ENDDO
            IF (LARPEGEF) THEN
              CALL PKGRIDA(NFDCFU,NIOCFU,NIOBFCF,NBLIOCF,LIOCFU,
     &             GFUBUF,NLENGFUB,NSTAGFUB,IFLDPTC,
     &             NPCKFCF,NEXPBCF)
            ELSE
              CALL PKGRIDG(NFDCFU,NIOCFU,NIOBFCF,NBLIOCF,LIOCFU,
     &             GFUBUF,NLENGFUB,NSTAGFUB,IFLDPTC,
     &             NPCKFCF,NEXPBCF)
            ENDIF 
          ENDIF    
          CALL WRSPEC
          IF (LARPEGEF) THEN
!            CALL PKSPECA
          ELSE
!           CALL PKSPECG
          ENDIF
        ENDIF    


!*       2. MODIFY PRECIPITATIONS FIELDS
!           ----------------------------

        IF (LLCFU) THEN
          CALL FPMODCFU
        ENDIF
        IF (LLXFU) THEN
          CALL FPMODXFU
        ENDIF

!*       3. PRINT OUT DIMENSIONS
!           --------------------

        IF (LTRACEFP) THEN
          WRITE(UNIT=NULOUT,FMT='('' GRIDFPOS PRINTS OUT '')')
          WRITE(UNIT=NULOUT,FMT='('' KFLDPHY = '',I4,'' KFLDCFU = '',
     &         I4,'' KFLDXFU = '',I4)') KFLDPHY,KFLDCFU,KFLDXFU
        ENDIF


!*       4. COMPUTE MAX. VALUES RELATED TO SOIL MOISTURE
!           --------------------------------------------

!*       4.1 COMPUTE INPUT MAX. VALUES RELATED TO SOIL MOISTURE

        IF( LARPEGEF ) THEN
! seems to be still a bug in maxgpfv ...
          CALL MAXGPFV(MWRENU0,WSXI)
          CALL MAXGPFV(MQLINU0,WDXI)
          IF (LEPHYS.AND.WCXO.EQ.-999.) THEN
            IC=2
            IV=2
            IFLDPTP=MSOILB0-1+(IV-1)*NCSS+IC
            CALL MAXGPFV(IFLDPTP,ZWCXI)
          ENDIF
        ELSE
!  not used ...
          WSXI=1.0
          WDXI=1.0
          ZWCXI=1.0
        ENDIF  


!*       4.2 COMPUTE OUTPUT MAX. VALUES RELATED TO SOIL MOISTURE

        IF (WSXO.EQ.-999.) THEN
          LLVALS=.FALSE.
          WSXO=WSXI
        ELSE
          LLVALS=.TRUE.
        ENDIF
        IF (WDXO.EQ.-999.) THEN
          LLVALD=.FALSE.
          WDXO=WDXI
        ELSE
          LLVALD=.TRUE.
        ENDIF
        IF (LEPHYS.AND.WCXO.EQ.-999.) THEN
          LLVALC=.FALSE.
          WCXO=ZWCXI
        ELSE
          LLVALC=.TRUE.
        ENDIF


!*       5. ALLOCATE BUFFER
!           ---------------

        IF (NFPPHYB.LT.KFLDPHY+KFLDXFU+KFLDCFU) THEN
          CALL ABOR1(' GRIDFPOS : OVERFLOW IS EXPECTED ON GPFPBUF !')
        ELSE
          ALLOCATE(GPFPBUF(NLENPFPBL))
          IF (LALLOPR) WRITE(NULOUT,9990) 'GPFPBUF  ',SIZE(GPFPBUF),
     &     SHAPE(GPFPBUF)
 9990     FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
        ENDIF

!*       6. PERFORM POST-PROCESSING
!           -----------------------

        CLCONF(1:9)='0000P0000'
        CALL SCAN2H(CLCONF)
        IF(LARPEGEF) THEN
          CALL WRHFP('I')
        ELSE
          IF( LDLAG ) THEN
            CALL WRMLFPL('I')
          ELSE
            CALL WRMLFP('I')
          ENDIF
        ENDIF


!*       7. RELEASE BUFFER
!           --------------

        DEALLOCATE(GPFPBUF)
        IF (LALLOPR) WRITE(NULOUT,9991) 'GPFPBUF  '
 9991   FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')


!*       8. RESET MAX. VALUES RELATED TO SOIL MOISTURE
!           ------------------------------------------

        IF (.NOT.LLVALS) THEN
          WSXO=-999.
        ENDIF
        IF (.NOT.LLVALD) THEN
          WDXO=-999.
        ENDIF
        IF (LEPHYS) THEN
          IF (.NOT.LLVALC) THEN
            WCXO=-999.
          ENDIF
        ENDIF


!*       9. RECOVER MODEL GRID-POINT DATA
!           -----------------------------

        IF (NSTOP.GT.0.AND..NOT.LFPART2) THEN
          CALL CPGRIDF(NIOGPP,NIOSSU,NGP,GPSSUBUF,GPPBUF,NLENGPPB,
     &     NSTAGPPB,LIOSSU,LIOGPP,NPCKFGP,NEXPBGP)      
          IF (LLXFU) THEN
            CALL CPGRIDF(NIOXFU,NIOSXF,NFDXFU,GPSXFBUF,XFUBUF,
     &       NLENXFUB,NSTAXFUB,LIOSXF,LIOXFU,NPCKFXF,
     &       NEXPBXF)      
          ENDIF    
          IF (LLCFU) THEN
            CALL CPGRIDF(NIOCFU,NIOSCF,NFDCFU,GPSCFBUF,GFUBUF,
     &       NLENGFUB,NSTAGFUB,LIOSCF,LIOCFU,NPCKFCF,
     &       NEXPBCF)      
          ENDIF   
          IF(.NOT.ALLOCATED(SPA3)) THEN
            CALL SUALSPA
          ENDIF
          CALL RDSPEC


!*       10. RELEASE SAVE BUFFERS
!            --------------------

          IF (.NOT.LIOSSU.AND.NGP.GT.0.AND.
     &     ALLOCATED(GPSSUBUF) ) THEN
            DEALLOCATE(GPSSUBUF)
          ENDIF
          IF (.NOT.LIOSXF.AND.NFDXFU.GT.0.AND.
     &     ALLOCATED(GPSXFBUF) ) THEN
            DEALLOCATE(GPSXFBUF)
          ENDIF
          IF (.NOT.LIOSCF.AND.NFDCFU.GT.0.AND.
     &     ALLOCATED(GPSCFBUF) ) THEN
            DEALLOCATE(GPSCFBUF)
          ENDIF 
        ENDIF    
      ENDIF
! ---------------------------------------------------------------------
      RETURN
      END SUBROUTINE GRIDFPOS
