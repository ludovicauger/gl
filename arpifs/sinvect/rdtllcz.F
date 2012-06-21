      SUBROUTINE RDTLLCZ (KUNIT,PVEIG)


      USE YOMDIM   , ONLY : NFLEVG   ,NSEFRE   ,NSPEC2G  ,NS3D     ,NS2D
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC
      USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
      USE YOMLAP   , ONLY : NSPINDXG
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,
     &            NSEC4    ,RSEC3    ,RSEC2
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *RDTLLCZ*


!     Purpose.
!     --------
!           Read from the files of the perturbations computed in conf 601
!     a field, and construct a state vector.

!**   Interface.
!     ----------
!        *CALL* *RDTLLCZ*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-10
!        R Buizza : 93-10-25
!        L Isaksen: 95-06-06 Reordering of spectral arrays
!        L Isaksen: 96-05-05 Adapted for Message Passing
!        R Buizza : 96-06-05 Read file in GRIB format   
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      INTEGER IGRIB(NSPEC2G)
      REAL PVEIG(NVADIM)

      REAL ZSPA3D(NFLEVG,NSEFRE,NS3D), ZSPA2D(NSEFRE,NS2D)
      REAL ZSPVORG(NSPEC2G,NFLEVG)
     &    ,ZSPDIVG(NSPEC2G,NFLEVG)
     &    ,ZSPTG(NSPEC2G,NFLEVG)
     &    ,ZSPQG(NSPEC2G,NFLEVG)
     &    ,ZSPP0G(NSPEC2G)
     &    ,ZFPDAT(NSPEC2G)

      LOGICAL       :: LLFIRST=.TRUE.
!     ------------------------------------------------------------------

!     1. Read from file KUNIT written by NALAN1
!     -------------------------------------------

      IOMASTER=1

!     1.1 Read record with informations

      WRITE(NULOUT,'('' >> Sub RDTLLCZ <<'')')
      WRITE(NULOUT,'('' - read from unit = '',I10)') KUNIT

!     1.2 Read a singular vector

!     - vorticity

      IF (MYPROC.EQ.IOMASTER) THEN
        DO JLEV=1,NFLEVG
          CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
          IF(IRET.EQ.0) THEN
!           CALL GRSVCK(0)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)
            DO JSP=1,NSPEC2G
              ZSPVORG(JSP,JLEV)=ZFPDAT(JSP)
            ENDDO
          ELSE
            WRITE(NULOUT,'('' >> RDTLLCZ: PBGRIB ERROR - VOR'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('RDTLLCZ: PBGRIB ERROR')
          ENDIF
        ENDDO

!     - divergence

        DO JLEV=1,NFLEVG
          CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
          IF(IRET.EQ.0) THEN
!           CALL GRSVCK(0)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)
            DO JSP=1,NSPEC2G
              ZSPDIVG(JSP,JLEV)=ZFPDAT(JSP)
            ENDDO
          ELSE
            WRITE(NULOUT,'('' >> RDTLLCZ: PBGRIB ERROR - DIV'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('RDTLLCZ: PBGRIB ERROR')
          ENDIF
        ENDDO

!     - temperature

        DO JLEV=1,NFLEVG
          CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
          IF(IRET.EQ.0) THEN
!           CALL GRSVCK(0)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)
            DO JSP=1,NSPEC2G
              ZSPTG(JSP,JLEV)=ZFPDAT(JSP)
            ENDDO
          ELSE
            WRITE(NULOUT,'('' >> RDTLLCZ: PBGRIB ERROR - T'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('RDTLLCZ: PBGRIB ERROR')
          ENDIF
        ENDDO

!     - ln(surface pressure)

        CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
        IF(IRET.EQ.0) THEN
!         CALL GRSVCK(0)
          CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)
          DO JSP=1,NSPEC2G
            ZSPP0G(JSP)=ZFPDAT(JSP)
          ENDDO
        ELSE
          WRITE(NULOUT,'('' >> RDTLLCZ: PBGRIB ERROR - ln(sp)'')')
          WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
          CALL ABOR1('RDTLLCZ: PBGRIB ERROR')
        ENDIF

!     - specific humidity

        DO JLEV=1,NFLEVG
          CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
          IF(IRET.EQ.0) THEN
!           CALL GRSVCK(0)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)
            DO JSP=1,NSPEC2G
              ZSPQG(JSP,JLEV)=ZFPDAT(JSP)
            ENDDO
          ELSE
            WRITE(NULOUT,'('' >> RDTLLCZ: PBGRIB ERROR - Q'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('RDTLLCZ: PBGRIB ERROR')
          ENDIF
        ENDDO

!     Control

!        WRITE(NULOUT,'('' >> RDTLCZTL: NSEC1'')')
!        DO JN=1,55
!          WRITE(NULOUT,'('' NSEC1('',I2,'')='',I9)') JN,NSEC1(JN)
!        ENDDO
!     -----------------------------------------------------------------

!     2. From Ensemble format to Lanczos ifs format

        DO JLEV=1,NFLEVG
          DO JSP=1,NSEFRE
            ZSPA3D(JLEV,JSP,1)=ZSPVORG(NSPINDXG(JSP),JLEV)
            ZSPA3D(JLEV,JSP,2)=ZSPDIVG(NSPINDXG(JSP),JLEV)
            ZSPA3D(JLEV,JSP,3)=ZSPTG  (NSPINDXG(JSP),JLEV)
            ZSPA3D(JLEV,JSP,4)=ZSPQG  (NSPINDXG(JSP),JLEV)
          ENDDO
        ENDDO

        DO JSP=1,NSEFRE
          ZSPA2D(JSP,1)=ZSPP0G(NSPINDXG(JSP))
        ENDDO
!     -----------------------------------------------------------------

!     3. Inverse of the decomposition of the state vector PVEIG into 
!        3D fields (ZSPA3D) and 2D field (ZSPA2D)

        IDIME=0
        DO JFIE=1,NS3D
          DO JNM=1,NSEFRE
            DO JLEV=1,NFLEVG
              IF(NVA3D(JFIE,JLEV).EQ.1) THEN
                IDIME=IDIME+1
                PVEIG(IDIME)=ZSPA3D(JLEV,JNM,JFIE)
              ENDIF
            ENDDO
          ENDDO
        ENDDO

        DO JFIE=1,NS2D
          IF(NVA2D(JFIE).EQ.1) THEN
            DO JNM=1,NSEFRE
              IDIME=IDIME+1
              PVEIG(IDIME)=ZSPA2D(JNM,JFIE)
            ENDDO
          ENDIF
        ENDDO

        IF(IDIME.NE.NVADIM) THEN
          WRITE(NULOUT,'('' >> ERROR RDTLLCZ IDIME.NE.NVADIM'')')
          CALL ABOR1('RDTLLCZ: ABOR1 CALLED')
        ENDIF
      ENDIF

!     Communicate NSEC1 to other PE's. AT the moment only NSEC1 is
!     used, and it has the hard coded dimension of 100 !!!

      IF (LLFIRST) THEN
        CALL COMMNSEC1(NSEC1,100)
        LLFIRST=.FALSE.
      ENDIF

!     -----------------------------------------------------------------

!*    4.    Message pass PVEIG

      IF (NPROC.GT.1) THEN
        ITAG1=601
        IF (MYPROC.EQ.IOMASTER) THEN

          DO JROC=2,NPROC
            CALL MPE_SEND(PVEIG,NVADIM,MREALT,NPRCIDS(JROC),ITAG1,0,0,
     &                   0,IERR)
            IF (IERR.LT.0) CALL ABOR1(' RDTLLCZ: ERROR IN MPE_SEND')
          ENDDO
        ELSE
          CALL MPE_RECV(PVEIG,NVADIM,MREALT,NPRCIDS(IOMASTER),ITAG1,0,
     &     0,0,IMSGLEN,ISENDR,ITAGR,IERR)
          IF (IERR.LT.0) CALL ABOR1(' RDTLLCZ : ERROR IN MPE_RECV')
          IF (IMSGLEN.NE.NVADIM) CALL ABOR1(' RDTLLCZ : '//
     &     ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
        ENDIF
      ENDIF


!     -----------------------------------------------------------------
      RETURN
      END SUBROUTINE RDTLLCZ
