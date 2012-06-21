      SUBROUTINE SPX2RGAD(PRVOR,PRDIV,PRT,PGVOR,PGDIV,PGT,KFILTJB,
     &                    KFILTJBPP,KUMVMOJB)

!**** *SPX2RG*  - SPLIT X INTO ROSSBY AND GRAVITY COMPONENTS - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPX2RGAD*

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
!        FLTMODEAD, FLTLBALAD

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
!                                 not Rossby (+ efficiency mods).
!        Bill Heckley:  2:03:93 - Project onto both Rossby and gravity
!        E.Andersson : 20:06:94 - No Grav-projection if no uni-var part
!        L.Isaksen   : 06:06:95 - Reordering of spectral arrays
!        L.Isaksen   : 05:05:96 - Adapted for Message Passing
!        E.Andersson : 08:07:96 - Fujitsu vectorisation
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
      USE YOMNMIA  , ONLY : NVMODF1  ,LRPROJ   ,LGPROJ
      USE YOMJG    , ONLY : LINBAL

      IMPLICIT LOGICAL(L)

      REAL PRVOR(NFLEVL,NSPEC2),PRDIV(NFLEVL,NSPEC2)
      REAL PRT(NFLEVL,NSPEC2)
      REAL PGVOR(NFLEVL,NSPEC2),PGDIV(NFLEVL,NSPEC2)
      REAL PGT(NFLEVL,NSPEC2)
      REAL ZSPEC(NSPEC2,3)

!     ------------------------------------------------------------------
      IF (LINBAL .OR. NVMODF1.EQ.NFLEVG) THEN
!     ------------------------------------------------------------------

!*      1.    NO UNI-VARIATE PART
!              -------------------

!*      1.5   STORE THE REMAINDER (ZERO)

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = 0.
            SPDIV(JLEV,JSP) = 0.
            SPT(JLEV,JSP)   = 0.
          ENDDO
        ENDDO

!*      1.4   STORE THE GRAVITY PROJECTION

        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PRVOR(JLEV,JSP) = PRVOR(JLEV,JSP) - PGVOR(JLEV,JSP)
            PRDIV(JLEV,JSP) = PRDIV(JLEV,JSP) - PGDIV(JLEV,JSP)
            PRT(JLEV,JSP)   = PRT(JLEV,JSP)   - PGT(JLEV,JSP)
          ENDDO
        ENDDO

!*      1.3   STORE THE ROSSBY PROJECTION

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = SPVOR(JLEV,JSP) + PRVOR(JLEV,JSP)
            SPDIV(JLEV,JSP) = SPDIV(JLEV,JSP) + PRDIV(JLEV,JSP)
            SPT(JLEV,JSP)   = SPT(JLEV,JSP)   + PRT(JLEV,JSP)
          ENDDO
        ENDDO
        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PRVOR(JLEV,JSP) = 0.
            PRDIV(JLEV,JSP) = 0.
            PRT(JLEV,JSP)   = 0.
          ENDDO
        ENDDO

!*      1.2   PROJECT

        IF (LINBAL) THEN
          CALL FLTLBALAD
        ELSE
          LRPROJ = .TRUE.
          LGPROJ = .FALSE.
          CALL FLTMODEAD(KFILTJB,KFILTJBPP,KUMVMOJB)
        ENDIF

!*      1.1   SAVE THE ORIGINAL FIELD

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = SPVOR(JLEV,JSP) + PGVOR(JLEV,JSP)
            SPDIV(JLEV,JSP) = SPDIV(JLEV,JSP) + PGDIV(JLEV,JSP)
            SPT(JLEV,JSP)   = SPT(JLEV,JSP)   + PGT(JLEV,JSP)
          ENDDO
        ENDDO
        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PGVOR(JLEV,JSP) = 0.
            PGDIV(JLEV,JSP) = 0.
            PGT(JLEV,JSP)   = 0.
          ENDDO
        ENDDO

!     ------------------------------------------------------------------
      ELSE
!     ------------------------------------------------------------------

!*      2.    WITH A UNI-VARIATE PART
!              -----------------------

!*      2.5   STORE THE GRAVITY PROJECTION AND THE RESIDUAL

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            ZSPEC(JSP,1)    = SPVOR(JLEV,JSP)
            PRVOR(JLEV,JSP) = PRVOR(JLEV,JSP) - SPVOR(JLEV,JSP)
            PGVOR(JLEV,JSP) = PGVOR(JLEV,JSP) - SPVOR(JLEV,JSP)
            SPVOR(JLEV,JSP) = PGVOR(JLEV,JSP)
            PGVOR(JLEV,JSP) = ZSPEC(JSP,1)
            ZSPEC(JSP,2)    = SPDIV(JLEV,JSP)
            PRDIV(JLEV,JSP) = PRDIV(JLEV,JSP) - SPDIV(JLEV,JSP)
            PGDIV(JLEV,JSP) = PGDIV(JLEV,JSP) - SPDIV(JLEV,JSP)
            SPDIV(JLEV,JSP) = PGDIV(JLEV,JSP)
            PGDIV(JLEV,JSP) = ZSPEC(JSP,2)
            ZSPEC(JSP,3)    = SPT(JLEV,JSP)
            PRT(JLEV,JSP)   = PRT(JLEV,JSP) - SPT(JLEV,JSP)
            PGT(JLEV,JSP)   = PGT(JLEV,JSP) - SPT(JLEV,JSP)
            SPT(JLEV,JSP)   = PGT(JLEV,JSP)
            PGT(JLEV,JSP)   = ZSPEC(JSP,3)
          ENDDO
        ENDDO

!*      2.4   COMPUTE THE GRAVITY PROJECTION

        LRPROJ = .FALSE.
        LGPROJ = .TRUE.
        CALL FLTMODEAD(KFILTJB,KFILTJBPP,KUMVMOJB)
        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PGVOR(JLEV,JSP) = PGVOR(JLEV,JSP) + SPVOR(JLEV,JSP)
            PGDIV(JLEV,JSP) = PGDIV(JLEV,JSP) + SPDIV(JLEV,JSP)
            PGT(JLEV,JSP)   = PGT(JLEV,JSP)   + SPT(JLEV,JSP)
          ENDDO
        ENDDO

!*      2.3   STORE THE ROSSBY PROJECTION

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = PRVOR(JLEV,JSP)
            SPDIV(JLEV,JSP) = PRDIV(JLEV,JSP)
            SPT(JLEV,JSP)   = PRT(JLEV,JSP)
          ENDDO
        ENDDO
        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PRVOR(JLEV,JSP) = 0.
            PRDIV(JLEV,JSP) = 0.
            PRT(JLEV,JSP)   = 0.
          ENDDO
        ENDDO

!*      2.2   COMPUTE THE ROSSBY PROJECTION

        LRPROJ = .TRUE.
        LGPROJ = .FALSE.
        CALL FLTMODEAD(KFILTJB,KFILTJBPP,KUMVMOJB)

!*      2.1   SAVE THE ORIGINAL FIELD

        DO JLEV=1,NFLEVL
!OCL NOALIAS
          DO JSP=1,NSPEC2
            SPVOR(JLEV,JSP) = SPVOR(JLEV,JSP) + PGVOR(JLEV,JSP)
            SPDIV(JLEV,JSP) = SPDIV(JLEV,JSP) + PGDIV(JLEV,JSP)
            SPT(JLEV,JSP)   = SPT(JLEV,JSP)   + PGT(JLEV,JSP)
          ENDDO
        ENDDO
        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PGVOR(JLEV,JSP) = 0.
            PGDIV(JLEV,JSP) = 0.
            PGT(JLEV,JSP)   = 0.
          ENDDO
        ENDDO

!     ------------------------------------------------------------------
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPX2RGAD
