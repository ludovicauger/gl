      SUBROUTINE PSINC(PSPA3,PSPA2)


      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSEFRE   ,NSPEC2   ,
     &            NS3D     ,NS2D     ,LGPQ
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LSPRT    ,LADJORO  ,LALLOPR  ,LMESSP
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NATLM0   ,NSPINDX
      USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G
      USE YOMNMIA  , ONLY : NITNMI

#ifdef DOC

!**** *PSINC* - pseudo inverse of truncation operator.

!     Purpose.
!     --------
!*          APPLY PSEUDO-INVERSE OF TRUNCATION TO THE INCREMENTS.

!**   Interface.
!     ----------
!        *CALL* *PSINC*


!        Explicit arguments :
!        --------------------
!                           PSPA3 : truncated upper-air spectral array.
!                           PSPA2 : truncated surface spectral array.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        JN THEPAUT *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-09-20
!        Modified : 94-03-23 J.-N. Thepaut/M.Hamrud Memory savings
!        Modified : 95-06-06 L. Isaksen   Reordering of spectral arrays
!        Modified : 95-11-21 F. Rabier Possibility of GPQ in trajectory
!        Modified : 95-11-21 F. Rabier Possibility of using TV in trajectory
!        Modified : 96-02-20 L. Isaksen   Adapted for Message Passing

#endif
      IMPLICIT LOGICAL (L)

      REAL PSPA3(NFLSUR,NTLPEC2G,NS3D+1), PSPA2(NTLPEC2G,NS2D)
      REAL ZFPDAT(NSPEC2)
      REAL,ALLOCATABLE :: ZBUF3(:,:,:), ZBUF2(:,:)
      INTEGER ITLPINDX(NTLEFRE)

!     ------------------------------------------------------------------
!*       0.1   DEFINE DIMENSIONING
!              -------------------

      I=0
      DO JN=0,NTLMAX
        DO JM=-JN,JN
          I=I+1
          IF(JM.LT.0) THEN
            ITLPINDX(I)=NATLM0(ABS(JM))+(JN-ABS(JM))*2+1
          ELSE
            ITLPINDX(I)=NATLM0(JM)+(JN-JM)*2
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*    1.   INITIALISE THE OLD ANALYSIS.
!          ----------------------------

      IF(LADJORO) THEN
        IITNMI=NITNMI
        NITNMI=2
        CALL CMAC


!     ------------------------------------------------------------------

!*    2. SAVE THE RESULT TEMPORARILY AND GET BACK OLD ANALYSIS.
!        ------------------------------------------------------


        CALL WRSPBUF(SPA3,SPA2,2)
        CALL RDSPBUF(SPA3,SPA2,1)

!     ------------------------------------------------------------------

!*    3. ADD INCREMENTS
!        --------------

!     3-D FIELDS

! If array contains TV, transform it to T before adding increment

        IF(LSPRT) THEN
          IF( LMESSP )THEN
            CALL SPECRTDM(1)
          ELSE
            CALL SPECRTSM(1)
          ENDIF
        ENDIF

        DO JVAR=1,NS3D
          DO JLEV=1,NFLEVL
            DO JNM=1,NTLEFRE
              ITL=ITLPINDX(JNM)
              INM=NSPINDX(JNM)
              SPA3(JLEV,INM,JVAR) = SPA3(JLEV,INM,JVAR)+
     &         PSPA3(JLEV,ITL,JVAR)
            ENDDO
          ENDDO
        ENDDO

!     2-D FIELDS
        DO JVAR=1,NS2D
          DO JNM=1,NTLEFRE
            ITL=ITLPINDX(JNM)
            INM=NSPINDX(JNM)
            SPA2(INM,JVAR) = SPA2(INM,JVAR)+PSPA2(ITL,JVAR)
          ENDDO
        ENDDO

!     ------------------------------------------------------------------

!*    4.   DO Q AND INITIALISE THE NEW ANALYSIS
!          ------------------------------------

!*       4.1   UPDATE HUMIDITY IN THE CASE OF GPQ

        IF(LGPQ) THEN
          IVAR=NS3D+1 
          DO JLEV=1,NFLEVL
            DO JNM=1,NSEFRE
              INM=NSPINDX(JNM)
              IF(JNM.LE.NTLEFRE) THEN
                ITL=ITLPINDX(JNM)
                ZFPDAT(INM)=PSPA3(JLEV,ITL,IVAR)
              ELSE
                ZFPDAT(INM)=0.
              ENDIF
            ENDDO
            CALL SUSPGPINC(ZFPDAT,JLEV)
          ENDDO
        ENDIF

!*       4.2   If array should contain TV, transform back from T 

        IF(LSPRT) THEN
          IF( LMESSP )THEN
            CALL SPECRTDM(0)
          ELSE
            CALL SPECRTSM(0)
          ENDIF
        ENDIF

!*       4.3   PERFORM INITIALISATION

        CALL CMAC

!     ------------------------------------------------------------------

!*    5.  COMPUTE THE INITIALISED TRUNCATED INCREMENTS.
!          --------------------------------------------

        ALLOCATE(ZBUF3(NFLEVL,NSPEC2,NS3D))
        ALLOCATE(ZBUF2(NSPEC2,NS2D))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 'ZBUF3    ',SIZE(ZBUF3),SHAPE(ZBUF3)
          WRITE(NULOUT,9990) 'ZBUF2    ',SIZE(ZBUF2),SHAPE(ZBUF2)
        ENDIF
        CALL RDSPBUF(ZBUF3,ZBUF2,2)

!     3-D FIELDS
        DO JVAR=1,NS3D
          DO JLEV=1,NFLEVL
            DO JNM=1,NSPEC2
              SPA3(JLEV,JNM,JVAR)=SPA3(JLEV,JNM,JVAR)-
     &         ZBUF3(JLEV,JNM,JVAR)
            ENDDO
          ENDDO
        ENDDO

!     2-D FIELDS
        DO JVAR=1,NS2D
          DO JNM=1,NSPEC2
            SPA2(JNM,JVAR)=SPA2(JNM,JVAR)-ZBUF2(JNM,JVAR)
          ENDDO
        ENDDO

        DEALLOCATE(ZBUF3)
        DEALLOCATE(ZBUF2)
        IF (LALLOPR) THEN
          WRITE(NULOUT,9991) 'ZBUF3    '
          WRITE(NULOUT,9991) 'ZBUF2    '
        ENDIF
        NITNMI=IITNMI
!     ------------------------------------------------------------------

!*    6. SIMPLE COPY OF PSP IN SP
!        ------------------------

      ELSE

!     3-D FIELDS
        DO JVAR=1,NS3D
          DO JLEV=1,NFLEVL
            DO JNM=1,NSEFRE
              INM=NSPINDX(JNM)
              IF(JNM.LE.NTLEFRE) THEN
                ITL=ITLPINDX(JNM)
                SPA3(JLEV,INM,JVAR)=PSPA3(JLEV,ITL,JVAR)
              ELSE
                SPA3(JLEV,INM,JVAR)=0.
              ENDIF
            ENDDO
          ENDDO
        ENDDO

!     2-D FIELDS

        DO JVAR=1,NS2D
          DO JNM=1,NSEFRE
            INM=NSPINDX(JNM)
            IF(JNM.LE.NTLEFRE) THEN
              ITL=ITLPINDX(JNM)
              SPA2(INM,JVAR)=PSPA2(ITL,JVAR)
            ELSE
              SPA2(INM,JVAR)=0.
            ENDIF
          ENDDO
        ENDDO

!     Q to GP space

        IF(LGPQ) THEN
          IVAR=NS3D+1 
          DO JLEV=1,NFLEVL
            DO JNM=1,NSEFRE
              INM=NSPINDX(JNM)
              IF(JNM.LE.NTLEFRE) THEN
                ITL=ITLPINDX(JNM)
                ZFPDAT(INM)=PSPA3(JLEV,ITL,IVAR)
              ELSE
                ZFPDAT(INM)=0.
              ENDIF
            ENDDO
            CALL SUSPGPINC(ZFPDAT,JLEV)
          ENDDO
        ENDIF

! If array should contain TV, transform it from T 

        IF(LSPRT) THEN
          IF( LMESSP )THEN
            CALL SPECRTDM(0)
          ELSE
            CALL SPECRTSM(0)
          ENDIF
        ENDIF

      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     --------------------------------------------------------------------

      RETURN
      END SUBROUTINE PSINC
