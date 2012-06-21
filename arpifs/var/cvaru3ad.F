      SUBROUTINE CVARU3AD(LDTOUQ)

!**** *CVARU3*    - TRANSFORMATION OF MODEL FIELDS *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X TO X'

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3*

!        INPUT:
!                   LDTOUQ : .TRUE.  Q field may be modified
!                            .FALSE. Q field is not touched

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *STEPOAD* - div by fc errors grid-point space-adjoint
!             *JGNRSAD* - div by fc errors spectral space-adjoint
!             *JGCORAD* - multiplication by sqrt of correlations (multitasked)
!             *USER_CLOCK* - timing


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 93-06-07
!        94-03-03 E. Andersson Multitasking spectral JG comp.
!        94-11-01 M.Hamrud : new configurations for transform steps
!        94-10-07 F. Bouttier  Change multitasking from N to M & interface
!        94-10-xx M. Hamrud    Multitasking diagnostics
!        96-05-05 L. Isaksen   Adapted for Message Passing
!        96-12-18 J.Barkmeijer & F.Bouttier    total energy Jb
!        97-10-06 D.Dent :  replace SECOND by USER_CLOCK
!        97-11-26 Mike Fisher  Zero m=n=0 component of SPVOR and SPDIV
!        98-07-06 E.Andersson  TOVS control variable
!        97-05    G. Gregoric and S. Issara 3DVAR ALADIN

!     ------------------------------------------------------------------


      USE YOMVAR   , ONLY : LTOVSCV
      USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL   ,NUMP
      USE YOMLAP   , ONLY : MYMS     ,NASM0
      USE YEMLAP   , ONLY : NESM0
      USE YOMSP    , ONLY : SPVOR    ,SPDIV
      USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR  ,LINVJGNRI
      USE YOMLUN   , ONLY : NULDILA  ,NULCONT
      USE YOMCT0   , ONLY : NTASKS   ,LMLTSK   ,LELAM   ,
     &           NCONF
      USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
      USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT NONE


      INTEGER ISTA(NTASKS), IEND(NTASKS)
      EXTERNAL JGCORAD
      LOGICAL LDTOUQ
      INTEGER ISMIN,IREST,IDUM,IBIDON,IREP,IM,JTASK,JMLOC

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER M
!           ----------------------------------------------------------

      IF(NGEOCOR.EQ.1) THEN
        IF(LMLTSK) THEN
          ISMIN=NSPEC2/NTASKS
          IREST=NSPEC2-NTASKS*ISMIN
          ISTA(1)=1
          IEND(NTASKS)=NSPEC2
          DO JTASK = 1,NTASKS-1
            IF (JTASK.LE.IREST) THEN
              IEND(JTASK)=ISTA(JTASK)+ISMIN+1-1
            ELSE
              IEND(JTASK)=ISTA(JTASK)+ISMIN-1
            ENDIF
            NTSKCA(3,JTASK)=JTASK
            NTSKCA(5,JTASK)=NSTKSZ
            NTSKCA(7,JTASK)=NSTKINC
            CALL TSKSTART(NTSKCA(1,JTASK),JGCORAD,LDTOUQ,ISTA(JTASK),
     &        IEND(JTASK))
            ISTA(JTASK+1)=IEND(JTASK)+1
          ENDDO
          CALL JGCORAD(LDTOUQ,ISTA(NTASKS),IEND(NTASKS))
          DO JTASK = 1,NTASKS-1
            CALL TSKWAIT(NTSKCA(1,JTASK))
          ENDDO
        ELSE
          CALL JGCORAD(LDTOUQ,1,NSPEC2)
        ENDIF
      ELSEIF(NGEOCOR.EQ.2)THEN
        IDUM=-99
        M=0
        CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,
     &              .FALSE.,1,NSMAX+1,IBIDON)
        CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,
     &              .FALSE.,1,NSMAX+1,IBIDON)
        IF(LMLTSK) THEN
          DO JTASK = 1,NTASKS-1
            NTSKCA(3,JTASK)=JTASK
            NTSKCA(5,JTASK)=NSTKSZ
            NTSKCA(7,JTASK)=NSTKINC
            CALL TSKSTART(NTSKCA(1,JTASK),JGCORAD,LDTOUQ,IDUM,IDUM)
          ENDDO
          CALL JGCORAD(LDTOUQ,IDUM,IDUM)
          DO JTASK = 1,NTASKS-1
            CALL TSKWAIT(NTSKCA(1,JTASK))
          ENDDO 
        ELSE
          CALL JGCORAD(LDTOUQ,IDUM,IDUM)
        ENDIF
        CALL LFIFER(IREP,NULDILA,'UNKNOWN')
        CALL LFIFER(IREP,NULCONT,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

!*    1.    DIVIDE BY FORECAST ERRORS
!           -------------------------

      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)
        IF (IM.EQ.0) then
          IF (LELAM) THEN
            SPVOR (1:NFLEVL,NESM0(0)) = 0.
            SPDIV (1:NFLEVL,NESM0(0)) = 0.
          ELSE
            SPVOR (1:NFLEVL,NASM0(0)) = 0.
            SPDIV (1:NFLEVL,NASM0(0)) = 0.
          ENDIF
        ENDIF
      ENDDO
      IF (NCONF .EQ. 131 .AND. LELAM) THEN
        CALL JGNRS(LDTOUQ)
!!        CALL EJGALFA(LDTOUQ)
      ELSE
        IF (LSPFCE) THEN
          CALL JGNRS(LDTOUQ)
        ELSE IF (LINVJGNRI) THEN
          CALL ABOR1 ('CVARU3AD: Adjoint of INVJGNRI not yet coded')
        ELSE
          CALL STEPOAD('0AA00GAG0')
        ENDIF
      ENDIF
      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)
        IF (IM.EQ.0) then
          IF (LELAM) THEN
            SPVOR (1:NFLEVL,NESM0(0)) = 0.
            SPDIV (1:NFLEVL,NESM0(0)) = 0.
          ELSE
            SPVOR (1:NFLEVL,NASM0(0)) = 0.
            SPDIV (1:NFLEVL,NASM0(0)) = 0.
          ENDIF
        ENDIF
      ENDDO

      IF(LTOVSCV) THEN
        WHERE(TOVSCVER(:,:).NE.RMDI)
     &    TOVSCVX(:,:)=TOVSCVX(:,:)/TOVSCVER(:,:)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVARU3AD
