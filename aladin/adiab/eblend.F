      SUBROUTINE EBLEND(KLEVSUR,KLEV,PSP,PSPBL)

!**** *EBLEND*  - Routine to couple in spectral space

!     Purpose.
!     --------
!           Spectral blending
!**   Interface.
!     ----------
!        *CALL* *EBLEND(.....)*

!        Explicit arguments :
!       KLEVSUR: first dimension of arrays  
!          KLEV: effective value of first dimension    
!           PSP: input arpege field (from e927), output blended field
!         PSPBL: input aladin forecast spectral field ("guess")


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation


!     Author.
!     -------
!        G. Radnoti LACE 
!     Modifications.
!     --------------
!        Original : 15/11/1996
!        Modified 97-04-25 VALPARAISO group : adaptation for distributed
!                                             memory
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM as global adresses


      USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPLM
      USE YOMCT0   , ONLY : NI0      ,NI1

      IMPLICIT LOGICAL (L)

      REAL,INTENT(INOUT) :: PSP(KLEVSUR,NSPEC2),PSPBL(KLEVSUR,NSPEC2)

      DO JLEV=1,KLEV
        IFRE=1
        DO JMLOC=1, NUMP
          IM=MYMS(JMLOC)
          DO  JN=0,NCPLM(IM)-1
            ZTWN=REAL(NMSMAX)*SQRT(REAL(IM*IM)/REAL(NMSMAX*NMSMAX) +
     &       REAL(JN*JN)/REAL(NSMAX*NSMAX)) 
            IF (ZTWN.LT.REAL(NI0)) THEN
              ZALP=0.
            ELSEIF (ZTWN.GT.REAL(NI1)) THEN
              ZALP=1.
            ELSE
              Z1=ZTWN-REAL(NI0)+1
              ZMAX=REAL(NI1-NI0+2)
              ZALP=3.*Z1*Z1/(ZMAX*ZMAX) - 2.*Z1*Z1/(ZMAX*ZMAX) 
            ENDIF
            PSP(JLEV,IFRE)=(1.-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,
     &       IFRE)
            IFRE=IFRE+1
            PSP(JLEV,IFRE)=(1.-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,
     &       IFRE)
            IFRE=IFRE+1        
            PSP(JLEV,IFRE)=(1.-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,
     &       IFRE)
            IFRE=IFRE+1
            PSP(JLEV,IFRE)=(1.-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,
     &       IFRE)
            IFRE=IFRE+1 
          ENDDO  !JN
        ENDDO  !JMLOC
      ENDDO  !JLEV

      RETURN
      END SUBROUTINE EBLEND
