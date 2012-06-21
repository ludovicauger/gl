      SUBROUTINE SUALSPA1


      USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,LALLOPR  ,LELAM    ,
     &            LRUBC
      USE YOMDIM   , ONLY : NFD2D    ,NFC2D    ,NSMAX    ,NSEFRE   ,
     &            NSPEC2   ,NS2D     ,NTCMAX   ,NCPEC2   ,NTMAX    ,
     &            NTPEC2   ,NUMP
      USE YOMSP    , ONLY : SPA2     ,SPD2D    ,SPSP     ,SPC2D    ,
     &            SPOR     ,SPEVELT1
      USE YOMLAP   , ONLY : NVALUE   ,NCVALUE  ,NTVALUE  ,NSTREL   ,
     &            MYMS     ,NSPINDXG ,NVAINDX  ,NSPNSUM  ,NTCINDX  ,
     &            REPSNM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NSTTYP   ,RSTRET
      USE YOMNUD   , ONLY : LNUDG
      USE YOMJG    , ONLY : NGEOBAL  ,NGEOCOR
      USE YEMSPBC  , ONLY : SPEVELT9 ,SPEVELT0

#ifdef DOC

!**** *SUALSPA1 * - Routine to allocate space for arrays where
!                   the local number of spectral coefficents need to be
!                   known

!     Purpose.
!     --------
!           Allocate space

!**   Interface.
!     ----------
!        *CALL* *SUALSPA1*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

      ALLOCATE(SPA2(NSPEC2,NS2D))
      IF(LLP)WRITE(IU,9) 'SPA2     ',SIZE(SPA2     ),SHAPE(SPA2     )
      IF(NFD2D.GT.0) THEN
        SPD2D => SPA2(1:NSPEC2,1:NFD2D)
        SPSP  => SPA2(1:NSPEC2,1)
        IF(LRUBC) THEN
          SPEVELT1  => SPA2(1:NSPEC2,2)
          SPEVELT1(:)=0.0
          ALLOCATE(SPEVELT0 (1:NSPEC2 ))
          WRITE(IU,9) 'SPEVELT0',SIZE(SPEVELT0),SHAPE(SPEVELT0)
          ALLOCATE(SPEVELT9 (1:NSPEC2 ))
          WRITE(IU,9) 'SPEVELT9',SIZE(SPEVELT9),SHAPE(SPEVELT9)
        ELSE
          SPEVELT1  => SPA2(1:NSPEC2,1)
        ENDIF
      ENDIF
      IF(NFC2D.GT.0) THEN
        SPC2D  => SPA2(1:NSPEC2,NFD2D+1:NFD2D+NFC2D)
        SPOR   => SPA2(1:NSPEC2,NFD2D+1)
      ENDIF

      ICONF=NCONF/100
      ALLOCATE(NVALUE (NSPEC2))
      IF(LLP)WRITE(IU,9) 'NVALUE   ',SIZE(NVALUE   ),SHAPE(NVALUE   )
      IF (NGEOCOR.EQ.2.OR.NSTTYP.NE.1.OR.ABS(RSTRET-1.).GE.1.E-14.AND. 
     &    .NOT.LELAM) THEN
        ALLOCATE(NCVALUE(NCPEC2))
        IF(LLP)WRITE(IU,9) 'NCVALUE  ',SIZE(NCVALUE  ),SHAPE(NCVALUE  )
        ALLOCATE(NTVALUE(NTPEC2))
        IF(LLP)WRITE(IU,9) 'NTVALUE  ',SIZE(NTVALUE  ),SHAPE(NTVALUE  )
      ENDIF
      IF (ICONF.NE.0.AND.ICONF.NE.2) THEN
        ALLOCATE(NSPINDXG(NSEFRE))
        IF(LLP)WRITE(IU,9) 'NSPINDXG ',SIZE(NSPINDXG ),SHAPE(NSPINDXG )
      ENDIF
      ALLOCATE(NTCINDX(NTCMAX))
      IF(LLP)WRITE(IU,9) 'NTCINDX  ',SIZE(NTCINDX  ),SHAPE(NTCINDX  )
      IF ((ICONF.NE.0.AND.ICONF.NE.2).OR.LNUDG) THEN
        ALLOCATE(NVAINDX(NSPEC2))
        IF(LLP)WRITE(IU,9) 'NVAINDX  ',SIZE(NVAINDX  ),SHAPE(NVAINDX  )
      ENDIF
      IF (NGEOBAL.EQ.2.OR.NGEOCOR.EQ.2.OR.NSMAX.LT.NTMAX) THEN
        ALLOCATE(NSTREL(NSPEC2))
        IF(LLP)WRITE(IU,9) 'NSTREL   ',SIZE(NSTREL   ),SHAPE(NSTREL   )
      ENDIF
      ALLOCATE(NSPNSUM(0:NSMAX))
      IF(LLP)WRITE(IU,9) 'NSPNSUM  ',SIZE(NSPNSUM  ),SHAPE(NSPNSUM  )

      ICOUNT=0
      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)
        DO JN=IM,NTMAX+2
          ICOUNT=ICOUNT+1
        ENDDO
      ENDDO
      ALLOCATE(REPSNM(ICOUNT))
      IF(LLP)WRITE(IU,9) 'REPSNM   ',SIZE(REPSNM   ),SHAPE(REPSNM   )


!     ------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUALSPA1

