      SUBROUTINE SUELAP

!**** *SUELAP * - Routine to initialize the Laplace space working common
!                           for ALADIN
!     Purpose.
!     --------
!           Initialize COMMON YEMLAP , initialize pointer arrays.

!**   Interface.
!     ----------
!        *CALL* *SUELAP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24
!        Modified : 96-02-01 A. Horanyi reorganization of spectral arrays
!        Modified : 97-11-13 A. Horanyi introduction of NVALUE and MVALUE
!        Modified : 97-11-21 R. El Khatib remove NCPL2MG, NCPL4MG ; 
!                      set NCPLM, NCPL2M, NCPL4M, NPME as global adresses
!        Modified : 98-12-11 C.Fischer compute NESPZERO
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NUMP     ,NSPEC2   ,
     &            NSPEC2G
      USE YOMCT0   , ONLY : LOUTPUT  ,NCONF    ,NPRINTLEV
      USE YEMGEO   , ONLY : EXWN     ,EYWN
      USE YOMLAP   , ONLY : NSPINDX  ,NSPINDXG ,NVAINDX  ,NSPNSUM  ,
     &            NVALUE   ,MYMS
      USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,NCPLM    ,NCPL2N   ,
     &            NCPL4N   ,NCPLN    ,RLEPDIN  ,RLEPINN  ,RLEPDIM  ,
     &            RLEPINM  ,NESM0    ,NESM0G   ,NPME     ,NPNE     ,
     &            MVALUE   ,NESPZERO
      USE YEMMUL   , ONLY : NEWRMX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYSETW   ,NPROCM

      IMPLICIT LOGICAL(L)

      INTEGER IKNTMP(0:NMSMAX),IKMTMP(0:NSMAX)
!      -----------------------------------------------------------------

!*       1.    Initialize Laplace space positioning.
!              -------------------------------------


      CALL ELLIPS(NSMAX,NMSMAX,IKNTMP,IKMTMP)

      DO JM=0,NMSMAX
        NCPLM (JM) = 1*(IKNTMP(JM)+1)
        NCPL2M(JM) = 2*(IKNTMP(JM)+1)
        NCPL4M(JM) = 4*(IKNTMP(JM)+1)
      ENDDO 
      NESM0G(0)=1
      NPME(0)=1
      DO JM=1,NMSMAX
        NESM0G(JM)=NESM0G(JM-1)+NCPL4M(JM-1)
        NPME  (JM)=NCPLM (JM-1)+NPME  (JM-1)
      ENDDO
      NEWRMX=MAXVAL(NCPL4M)

      DO JN=0,NSMAX
        NCPLN (JN) = 1*(IKMTMP(JN)+1)
        NCPL2N(JN) = 2*(IKMTMP(JN)+1)
        NCPL4N(JN) = 4*(IKMTMP(JN)+1)
      ENDDO
      NPNE(0)=1
      DO JN=1,NSMAX
        NPNE(JN)=NCPLN(JN-1)+NPNE(JN-1)
      ENDDO

      IF (LOUTPUT) THEN
        WRITE(UNIT=NULOUT,FMT='('' NCPL2M,NCPLM'')')
        WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL2M
        WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPLM
        WRITE(UNIT=NULOUT,FMT='('' NCPL2N,NCPLN'')')
        WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL2N
        WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPLN
        WRITE(UNIT=NULOUT,FMT='(''    NPME    '')')
        WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')NPME
        WRITE(UNIT=NULOUT,FMT='(''    NPNE    '')')
        WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')NPNE
        WRITE(UNIT=NULOUT,FMT='('' NESM0G'')')
        WRITE(UNIT=NULOUT,FMT='(30(1X,I4))')NESM0G
        WRITE(UNIT=NULOUT,FMT='('' NCPL4M,NESM0'')')
        WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL4M
        WRITE(UNIT=NULOUT,FMT='(30(1X,I4))')NESM0
      ENDIF

!      -----------------------------------------------------------------

!*       2.    Initialize Laplacian operator and its inverse.
!              ----------------------------------------------


      DO JM=0,NMSMAX
        DO JN=1,NCPLM(JM)-1
          RLEPDIM(NPME(JM)+JN)=-((REAL(JM)**2)*(EXWN**2)+
     &                           (REAL(JN)**2)*(EYWN**2))
          RLEPINM(NPME(JM)+JN)=1./RLEPDIM(NPME(JM)+JN)
        ENDDO
      ENDDO

      DO JM=1,NMSMAX
        RLEPDIM(NPME(JM))=-(REAL(JM)**2)*(EXWN**2)
        RLEPINM(NPME(JM))=1./RLEPDIM(NPME(JM))
      ENDDO
      RLEPDIM(NPME(0))=0.
      RLEPINM(NPME(0))=0.

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
        WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
        WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPDIM
        WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
        WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
        WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPINM
      ENDIF

      DO JN=0,NSMAX
        DO JM=1,NCPLN(JN)-1
          RLEPDIN(NPNE(JN)+JM)=-((REAL(JN)**2)*(EYWN**2)+
     &                           (REAL(JM)**2)*(EXWN**2))
          RLEPINN(NPNE(JN)+JM)=1./RLEPDIN(NPNE(JN)+JM)
        ENDDO
      ENDDO

      DO JN=1,NSMAX
        RLEPDIN(NPNE(JN))=-(REAL(JN)**2)*(EYWN**2)
        RLEPINN(NPNE(JN))=1./RLEPDIN(NPNE(JN))
      ENDDO
      RLEPDIN(NPNE(0))=0.
      RLEPINN(NPNE(0))=0.

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
        WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
        WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPDIN
        WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
        WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
        WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPINN
      ENDIF

!      -----------------------------------------------------------------

!*       3.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------


      ICONF=NCONF/100

      I=0
      DO JN=0,NSMAX
        DO JM=0,NCPLN(JN)-1
          IF (NPROCM(JM).EQ.MYSETW) THEN
            DO JJP=1,4
              I=I+1
              NSPINDX(I)=NESM0(JM)+4*JN+(JJP-1)
            ENDDO
          ENDIF
        ENDDO
        NSPNSUM(JN)=I
      ENDDO
!     Relationship between degree of freedom and wavenumbers 
!     (needed for variational)
      IC=1
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPLM(IM)-1
          DO JJ=0,3
            NVALUE(IC+JJ)=JN
            MVALUE(IC+JJ)=IM
          ENDDO
          IC=IC+4
        ENDDO
      ENDDO
      IC=IC-1
      IF (IC.NE.NSPEC2) THEN
        WRITE(NULOUT,*) 'PROBLEM WITH NVALUE, MVALUE CALULATIONS'
        CALL ABOR1('SUELAP : ABOR1 CALLED')
      ENDIF


      IF (ICONF.NE.0.AND.ICONF.NE.2) THEN
        I=0
        DO JN=0,NSMAX
          DO JM=0,NCPLN(JN)-1
            DO JJP=1,4
              I=I+1
              NSPINDXG(I)=NESM0G(JM)+4*JN+(JJP-1)
            ENDDO
          ENDDO
        ENDDO
!       Relationship between control variable space and global spectral space
!       Also used for spectral nudging data extraction
        I=0
        DO JM=0,NMSMAX
          DO JN=0,NCPLM(JM)-1
            IEWR=4*JN
            DO JJP=1,4
              I=I+1
              NVAINDX(I)=NESM0G(JM)+IEWR+(JJP-1)
            ENDDO
          ENDDO
        ENDDO     
      ENDIF

!       Global adresses of those spectral coefficients which are always zero

      NESPZERO(0) = NESM0G(0) + 1
      I = 1
! m=0
      DO JN = 0,NSMAX
        NESPZERO(I) = NESM0G(0) + 2 + 4*JN
        I = I + 1
        NESPZERO(I) = NESM0G(0) + 3 + 4*JN
        I = I + 1
      ENDDO
! n=0
      DO JM = 1,NMSMAX
        NESPZERO(I) = NESM0G(JM) + 1
        I = I + 1
        NESPZERO(I) = NESM0G(JM) + 3
        I = I + 1
      ENDDO


      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        IF (ICONF.NE.0.AND.ICONF.NE.2) THEN
          WRITE(UNIT=NULOUT,FMT='(''    NSPINDXG   '')')
          WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NSPINDXG(I),I=1,NSPEC2G)
        ENDIF
        ISEFRE=NSPNSUM(NSMAX)
        WRITE(UNIT=NULOUT,FMT='(''    NSPINDX    '')')
        WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NSPINDX(I),I=1,ISEFRE)
        WRITE(UNIT=NULOUT,FMT='(''    NVALUE    '')')
        WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NVALUE(I),I=1,NSPEC2)
        WRITE(UNIT=NULOUT,FMT='(''    MVALUE    '')')
        WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(MVALUE(I),I=1,NSPEC2)
        WRITE(UNIT=NULOUT,FMT='(''NEWRMX = '',I4)') NEWRMX
      ENDIF

      RETURN
      END SUBROUTINE SUELAP
