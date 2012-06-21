      SUBROUTINE PRESPFPOS(CDCONF,LDVPP,LDHFP,LDRESP)

      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,LARPEGEF ,LFPOS    ,
     &            NSTOP    ,LIOSUA   ,LIOGPUA  ,LALLOPR  ,LIOGPP   ,
     &            LIOSSU
      USE YOMSP    , ONLY : SPA2     ,SPA3
      USE YOMDIM   , ONLY : NSPEC2   ,NFGPUA   ,NFLEVL   ,NS2D     ,
     &            NS3D
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOSUA   ,
     &            NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,NEXPBGP  ,
     &            NIOSSU
      USE YOMGPSK  , ONLY : GPSUABUF
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDPHY  , ONLY : NGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGPSK  , ONLY : GPSSUBUF
      USE PTRGP0   , ONLY : MTRENU0

#ifdef DOC

!**** *PRESPFPOS*  - Prepare before dynamic post-processing

!     Purpose.
!     --------
!        To save and possibly pack the data before post-processing
!         If in-line vertical post-processing (=> packing) : 
!         - pack spectral arrays
!         - save and pack gridpoint upperair fields
!         - save gridpoint surface fields and pack Ts
!         After post-processing : 
!         - reset gridpoint orography
!         - recover gridpoint upperair fields
!         - recover gridpoint surface fields (for Ts)
!         Remark : saving and recovering the whole surface field buffer
!         just to handle with Ts is a heavy but easy way to do things ... 
!
!**   Interface.
!     ----------
!        *CALL* *PRESPFPOS(CDCONF,LDVPP,LDHFP)

!        Explicit arguments :
!        --------------------
!           CDCONF : configuration of inverse legendre transforms
!           LDVPP  : .TRUE. if vertical   post-processing expected
!           LDHFP  : .TRUE. if horizontal post-processing expected
!           LDRESP : .TRUE. if model data should be read


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    
!        WRSPEC   - write out spectral arrays
!        RDSPEC   - read in spectral arrays
!        SPACONVERT - convert model fields spectral array into file fields spectral arrays and reverse
!        PKGRIDA  - pack gridpoint arrays/workfile - Arpege
!        PKGRIDG  - pack gridpoint arrays/workfile - Ifs
!        CPGRIDF  - copy gridpoint arrays/workfile
!        PKSPECA  - pack spectral arrays/workfile - Arpege
!        PKSPECG  - pack spectral arrays/workfile - Ifs
!        Called by STEPO

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-01-28 from STEPO
!     ------------------------------------------------------------------
#endif

      CHARACTER*1, INTENT(IN) :: CDCONF
      LOGICAL,     INTENT(IN) :: LDVPP, LDHFP
      LOGICAL,     INTENT(INOUT) :: LDRESP

!     LLFSCAN: .TRUE. if first scan of post-processing

      LOGICAL    :: LLFSCAN=.TRUE.

      REAL ZSPEC(NSPEC2,NFLEVL*NS3D+NS2D)
      INTEGER IFLDPTU(NFGPUA), ITRENU0(NGP)
!      -----------------------------------------------------------

!*       1.    VARIOUS INITIALIZATION
!              ----------------------

      IF (NCONF/100.EQ.1) THEN
        LDRESP=.FALSE.
      ENDIF
      IF (LFPART2) THEN
        LDRESP=.FALSE.
        LLFSCAN=.TRUE.
      ENDIF

!*       2.    PREPARE FOR POST-PROCESSING
!              ---------------------------

      IF (LFPOS.OR.LDVPP) THEN 
!       Read model spectral arrays ?  
        IF (CDCONF.EQ.'A'.AND.LDRESP) THEN
        CALL RDSPEC(LFPOS)
          IF (NSTOP.GT.0.AND..NOT.LFPART2) THEN
            IF (NFGPUA.GT.0) THEN
              CALL CPGRIDF(NIOGPUA,NIOSUA,NFGPUA,GPSUABUF,GPUABUF,
     &         NLENGUB,NSTAGUB,LIOSUA,LIOGPUA,NPCKFGU,NEXPBGU)
              IF (.NOT.LIOSUA.AND.ALLOCATED(GPSUABUF) ) THEN
                DEALLOCATE(GPSUABUF)
                IF (LALLOPR) THEN
                  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')') 
     &            'GPSUABUF '
                ENDIF
              ENDIF
            ENDIF
            IF (MTRENU0.GT.0) THEN
              CALL CPGRIDF(NIOGPP,NIOSSU,NGP,GPSSUBUF,GPPBUF,NLENGPPB,
     &         NSTAGPPB,LIOSSU,LIOGPP,NPCKFGP,NEXPBGP)
              IF (.NOT.LIOSSU.AND.ALLOCATED(GPSSUBUF) ) THEN
                DEALLOCATE(GPSSUBUF)
                IF (LALLOPR) THEN
                  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')')
     &            'GPSSUBUF '
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
        IF (CDCONF.NE.'0'.AND.LDVPP) THEN
!         Save model spectral arrays
          IF(LLFSCAN) THEN
            CALL WRSPEC
            LDRESP=.TRUE.
          ENDIF
          IF (NSTOP.GT.0.AND..NOT.LFPART2) THEN
!           Set fields to be packed
            CALL SPACONVERT(.TRUE.)
!           Packing
            IFLD=0
            DO JF=1,NS3D
              DO JLEV=1,NFLEVL
                IFLD=IFLD+1
                DO JS=1,NSPEC2
                  ZSPEC(JS,IFLD)=SPA3(JLEV,JS,JF)
                ENDDO
              ENDDO
            ENDDO
            DO JF=1,NS2D
              IFLD=IFLD+1
              DO JS=1,NSPEC2
                ZSPEC(JS,IFLD)=SPA2(JS,JF)
              ENDDO
            ENDDO
            IF (LARPEGEF) THEN
              CALL PKSPECA(ZSPEC,IFLD)
            ELSE
              CALL PKSPECG(ZSPEC,IFLD)
            ENDIF
            IFLD=0
            DO JF=1,NS3D
              DO JLEV=1,NFLEVL
                IFLD=IFLD+1
                DO JS=1,NSPEC2
                  SPA3(JLEV,JS,JF)=ZSPEC(JS,IFLD)
                ENDDO
              ENDDO
            ENDDO
!           Here below : orography is packed as the others. This is not safe, 
!           but it is correct since orography is not used in spectral space
!           in the post-processing and SUOROG is not called.
            DO JF=1,NS2D
              IFLD=IFLD+1
              DO JS=1,NSPEC2
                SPA2(JS,JF)=ZSPEC(JS,IFLD)
              ENDDO
            ENDDO
!           Reset model fields
            CALL SPACONVERT(.FALSE.) 
            IF (NFGPUA.GT.0) THEN
              IF (.NOT.LIOSUA.AND..NOT.ALLOCATED(GPSUABUF)) THEN
                ALLOCATE(GPSUABUF(NLENGUB))
                IF (LALLOPR) THEN
                  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',
     &             8I8)') 'GPSUABUF ',SIZE(GPSUABUF),SHAPE(GPSUABUF)
                ENDIF
                CALL CPGRIDF(NIOSUA,NIOGPUA,NFGPUA,GPUABUF,GPSUABUF,
     &           NLENGUB,NSTAGUB,LIOGPUA,LIOSUA,NPCKFGU,NEXPBGU)
                DO JF=1,NFGPUA
                  IFLDPTU(JF)=JF
                ENDDO
                IF (LARPEGEF) THEN
                  CALL PKGRIDA(NFGPUA,NFGPUA,NIOGPUA,IDUM,IDUM,LIOGPUA,
     &             GPUABUF,NLENGUB,NSTAGUB,IFLDPTU,NPCKFGU,NEXPBGU)
                ELSE
                  CALL PKGRIDG(NFGPUA,NFGPUA,NIOGPUA,IDUM,IDUM,LIOGPUA,
     &             GPUABUF,NLENGUB,NSTAGUB,IFLDPTU,NPCKFGU,NEXPBGU)
                ENDIF
              ENDIF
            ENDIF
            IF (MTRENU0.GT.0) THEN
              IF (.NOT.LIOSSU.AND..NOT.ALLOCATED(GPSSUBUF)) THEN
                ALLOCATE(GPSSUBUF(NLENGPPB))
                IF (LALLOPR) THEN
                  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',
     &             8I8)') 'GPSSUBUF ',SIZE(GPSSUBUF),SHAPE(GPSSUBUF)
                ENDIF
              ENDIF
              CALL CPGRIDF(NIOSSU,NIOGPP,NGP,GPPBUF,GPSSUBUF,NLENGPPB,
     &         NSTAGPPB,LIOGPP,LIOSSU,NPCKFGP,NEXPBGP)
              ITRENU0(1)=MTRENU0
              IF (LARPEGEF) THEN
                CALL PKGRIDA(NGP,1,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,
     &           NLENGPPB,NSTAGPPB,ITRENU0,NPCKFGP,NEXPBGP)
              ELSE
                CALL PKGRIDG(NGP,1,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,
     &           NLENGPPB,NSTAGPPB,ITRENU0,NPCKFGP,NEXPBGP)
              ENDIF
            ENDIF
          ENDIF
!         Reset LLFSCAN for next call
          LLFSCAN=.FALSE.
        ELSEIF (CDCONF.EQ.'0'.AND..NOT.LDHFP) THEN
!         Lagged vertical pp =>Reset LLFSCAN/LDRESP for next call
          LDRESP=.TRUE.
          LLFSCAN=.TRUE.
        ELSEIF (.NOT.LDHFP) THEN
!         Reset LLFSCAN/LDRESP for next call
          LDRESP=.FALSE.
          LLFSCAN=.TRUE.
        ENDIF
      ELSEIF (CDCONF.EQ.'A'.AND.LDRESP) THEN
        IF(.NOT.ALLOCATED(SPA3)) CALL SUALSPA
        CALL RDSPEC(LFPOS)
        LDRESP=.FALSE.
        LLFSCAN=.TRUE.
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRESPFPOS
