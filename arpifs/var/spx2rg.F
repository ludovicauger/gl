      SUBROUTINE SPX2RG(PRVOR,PRDIV,PRT,PGVOR,PGDIV,PGT,KFILTJB,
     &                  KFILTJBPP,KUMVMOJB)

!**** *SPX2RG*  - SPLIT X INTO ROSSBY AND GRAVITY COMPONENTS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPX2RG

!        Explicit arguments :
!        --------------------
!        Output: PRVOR, PRDIV, PRT     Rossby  mode component
!        Output: PGVOR, PGDIV, PGT     Gravity mode component
!        Input : KFILTJB               Number of vertical modes in Jb
!        Input : KFILTJBPP             Number of vertical modes in Jb
!                                      handled by this PE
!        Input : KUMVMOJB              Number of vertical modes in Jb
!                                      for each B-set

!        Implicit arguments :
!        --------------------
!        Input:  SPVOR, SPDIV, SPT     Total fields
!        Output: SPVOR, SPDIV, SPT     Residual component

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        FLTMODE, FLTLBAL

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley           *ECMWF*

!     Modifications.
!     --------------
!        Original    : 92-03-05
!        E.Andersson :  3:09:92 - Use Lin. Bal. Eq. (Not FLTMODE)
!        Bill Heckley:  2:02:93 - Hough projection is now onto gravity,
!                                 not Rossby.
!        Bill Heckley:  2:03:93 - Project onto both Rossby and gravity
!        E.Andersson : 20:06:94 - No Grav-projection if no uni-var part
!        L.Isaksen   : 06:06:95 - Reordering of spectral arrays
!        L. Isaksen  : 20:02:96 - NFLEV --> NFLEVG
!        L.Isaksen   : 05:05:96 - Number of vertical modes as argument
!        E.Andersson : 08:07:96 - Fujitsu vectorisation
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROCB
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
      USE YOMNMIA  , ONLY : NVMODF1  ,LRPROJ   ,LGPROJ
      USE YOMJG    , ONLY : LINBAL

      IMPLICIT LOGICAL(L)

      REAL PRVOR(NFLEVL,NSPEC2),PRDIV(NFLEVL,NSPEC2)
      REAL PRT(NFLEVL,NSPEC2)
      REAL PGVOR(NFLEVL,NSPEC2),PGDIV(NFLEVL,NSPEC2)
      REAL PGT(NFLEVL,NSPEC2)
      INTEGER KUMVMOJB(NPROCB)

      REAL ZSPEC(NSPEC2,3)

!     ------------------------------------------------------------------
      IF (LINBAL .OR. NVMODF1.EQ.NFLEVG) THEN
!     ------------------------------------------------------------------

!*       1.    NO UNI-VARIATE PART
!              -------------------


!*      1.1   SAVE THE ORIGINAL FIELD

        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PGVOR(JLEV,JSP) = SPVOR(JLEV,JSP)
            PGDIV(JLEV,JSP) = SPDIV(JLEV,JSP)
            PGT(JLEV,JSP) =   SPT(JLEV,JSP)
          ENDDO
        ENDDO

!*      1.2   PROJECT

        IF (LINBAL) THEN
          CALL FLTLBAL
        ELSE
          LRPROJ = .TRUE.
          LGPROJ = .FALSE.
          CALL FLTMODE(KFILTJB,KFILTJBPP,KUMVMOJB)
        ENDIF

!*       1.3   STORE THE ROSSBY PROJECTION

        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PRVOR(JLEV,JSP) = SPVOR(JLEV,JSP)
            PRDIV(JLEV,JSP) = SPDIV(JLEV,JSP)
            PRT(JLEV,JSP)   = SPT(JLEV,JSP)
          ENDDO
        ENDDO

!*      1.4   STORE THE GRAVITY PROJECTION

        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PGVOR(JLEV,JSP) = PGVOR(JLEV,JSP) - PRVOR(JLEV,JSP)
            PGDIV(JLEV,JSP) = PGDIV(JLEV,JSP) - PRDIV(JLEV,JSP)
            PGT(JLEV,JSP)   = PGT(JLEV,JSP)   - PRT(JLEV,JSP)
          ENDDO
        ENDDO

!*       1.5   STORE THE REMAINDER (ZERO)

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = 0.
            SPDIV(JLEV,JSP) = 0.
            SPT(JLEV,JSP)   = 0.
          ENDDO
        ENDDO

!     ------------------------------------------------------------------
      ELSE
!     ------------------------------------------------------------------

!*       2.    WITH A UNI-VARIATE PART
!              -----------------------


!*       2.1   SAVE THE ORIGINAL FIELD

        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PGVOR(JLEV,JSP) = SPVOR(JLEV,JSP)
            PGDIV(JLEV,JSP) = SPDIV(JLEV,JSP)
            PGT(JLEV,JSP) =   SPT(JLEV,JSP)
          ENDDO
        ENDDO

!*       2.2   COMPUTE THE ROSSBY PROJECTION

        LRPROJ = .TRUE.
        LGPROJ = .FALSE.
        CALL FLTMODE(KFILTJB,KFILTJBPP,KUMVMOJB)

!*       2.3   STORE THE ROSSBY PROJECTION

        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PRVOR(JLEV,JSP) = SPVOR(JLEV,JSP)
            PRDIV(JLEV,JSP) = SPDIV(JLEV,JSP)
            PRT(JLEV,JSP)   = SPT(JLEV,JSP)
          ENDDO
        ENDDO

!*       2.4   COMPUTE THE GRAVITY PROJECTION

        LRPROJ = .FALSE.
        LGPROJ = .TRUE.
        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = PGVOR(JLEV,JSP)
            SPDIV(JLEV,JSP) = PGDIV(JLEV,JSP)
            SPT(JLEV,JSP)   = PGT(JLEV,JSP)
          ENDDO
        ENDDO
        CALL FLTMODE(KFILTJB,KFILTJBPP,KUMVMOJB)

!*       2.5   STORE THE GRAVITY PROJECTION AND THE RESIDUAL

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            ZSPEC(JSP,1)    = PGVOR(JLEV,JSP)
            PGVOR(JLEV,JSP) = SPVOR(JLEV,JSP)
            SPVOR(JLEV,JSP) = ZSPEC(JSP,1)-PRVOR(JLEV,JSP)-
     &                        PGVOR(JLEV,JSP)
            ZSPEC(JSP,2)    = PGDIV(JLEV,JSP)
            PGDIV(JLEV,JSP) = SPDIV(JLEV,JSP)
            SPDIV(JLEV,JSP) = ZSPEC(JSP,2)-PRDIV(JLEV,JSP)-
     &                        PGDIV(JLEV,JSP)
            ZSPEC(JSP,3)    = PGT(JLEV,JSP)
            PGT(JLEV,JSP)   = SPT(JLEV,JSP)
            SPT(JLEV,JSP)   = ZSPEC(JSP,3)-PRT(JLEV,JSP)-PGT(JLEV,JSP)
          ENDDO
        ENDDO

!     ------------------------------------------------------------------
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPX2RG
