      SUBROUTINE ERDTLLCZ (KUNIT,PVEIG)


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
      USE YEMCVA   , ONLY : NVA1D
      USE YOMTAG   , ONLY : MTAGLCZ

#ifdef DOC

!**** *ERDTLLCZ*


!     Purpose.
!     --------
!           Read from the files of the perturbations computed in conf 601
!     a field, and construct a state vector.

!**   Interface.
!     ----------
!        *CALL* *ERDTLLCZ*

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
!        C Fischer: 98-05-19 Add mean wind perturbation in Aladin case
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
      REAL ZSPA1D(NFLEVG,2)

      LOGICAL       :: LLFIRST=.TRUE.
!     ------------------------------------------------------------------

!     1. Read from file KUNIT written by NALAN1
!     -------------------------------------------

      IOMASTER=1

!     1.1 Read record with informations

      WRITE(NULOUT,'('' >> Sub ERDTLLCZ <<'')')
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
            WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - VOR'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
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
            WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - DIV'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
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
            WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - T'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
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
          WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - ln(sp)'')')
          WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
          CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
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
            WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - Q'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
          ENDIF
        ENDDO

!     - mean wind

        DO JLEV=1,NFLEVG
          CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
          IF(IRET.EQ.0) THEN
!           CALL GRSVCK(0)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)
            DO JSP=1,NSPEC2G,2
              ZSPA1D(JLEV,1)=ZFPDAT(JSP)
              ZSPA1D(JLEV,2)=ZFPDAT(JSP+1)
            ENDDO
          ELSE
            WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - DIV'')')
            WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
            CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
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
          IF(NVA3D(JFIE).EQ.1) THEN
            DO JNM=1,NSEFRE
              DO JLEV=1,NFLEVG
                IDIME=IDIME+1
                PVEIG(IDIME)=ZSPA3D(JLEV,JNM,JFIE)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

        DO JFIE=1,NS2D
          IF(NVA2D(JFIE).EQ.1) THEN
            DO JNM=1,NSEFRE
              IDIME=IDIME+1
              PVEIG(IDIME)=ZSPA2D(JNM,JFIE)
            ENDDO
          ENDIF
        ENDDO

        DO JFIE=1,2
          DO JLEV=1,NFLEVG
            IF (NVA1D(JFIE,JLEV).EQ.1) THEN
              IDIME=IDIME+1
              PVEIG(IDIME)=ZSPA1D(JLEV,JFIE)
            ENDIF
          ENDDO
        ENDDO

        IF(IDIME.NE.NVADIM) THEN
          WRITE(NULOUT,'('' >> ERROR ERDTLLCZ IDIME.NE.NVADIM'')')
          CALL ABOR1('ERDTLLCZ: ABOR1 CALLED')
        ENDIF
      ENDIF

!     Communicate NSEC1 to other PE's. AT the moment only NSEC1 is
!     used, and it has the hard coded dimension of 100 !!!

      IF (LLFIRST) THEN
        ITAG=MTAGLCZ
        CALL COMMINT(NSEC1,100,IOMASTER,ITAG)
        LLFIRST=.FALSE.
      ENDIF

!     -----------------------------------------------------------------

!*    4.    Message pass PVEIG

      IF (NPROC.GT.1) THEN
        ITAG1=MTAGLCZ+1
        CALL COMMREAL(PVEIG,NVADIM,IOMASTER,ITAG1)
      ENDIF


!     -----------------------------------------------------------------
      RETURN
      END SUBROUTINE ERDTLLCZ
