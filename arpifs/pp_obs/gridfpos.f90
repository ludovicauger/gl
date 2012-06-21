      SUBROUTINE GRIDFPOS (LDCFU,LDPHYX,LDRQCFU,LDRQPHYX,
     &                     KFLDCFU,KFLDPHY,KFLDXFU,LDLAG)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LFPART2  ,NSTOP    ,LARPEGEF ,LALLOPR
      USE YOMDIM   , ONLY : NFPPHYB
      USE YOMDPHY  , ONLY : NCSS
      USE YOMFPC   , ONLY : WSXI     ,WDXI     ,WSXO     ,WDXO     ,
     &            WCXO     ,LTRACEFP
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMPHY   , ONLY : LMPHYS
      USE PTRGP0   , ONLY : MSOILB0  ,MQLINU0  ,MWRENU0
      USE YOMFPG   , ONLY : LFPOSHOR, LFPEZO
      USE YOMFPEZO , ONLY : NLENAUXFPBL, GFPAUXBUF
#ifdef DOC

!**** *GRIDFPOS*  - Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        Performs horizontal post-processing on physical fields and
!        fluxes

!**   INTERFACE.
!     ----------
!       *CALL* *GRIDFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDCFU   : Post-processing on cumulated fluxes
!           LDPHYX  : Post-processing on physical fields or instantaneous fluxes
!           LDLAG   : Post-processing physics fields if called in lagged mode
!           LDRQCFU : cumulated fluxes activated
!           LDRQPHYX: Physics or instantaneous fluxes activated
!           KFLDCFU : Number of cumulated fluxes to be post-processed
!           KFLDPHY : Number of physical fields to be post-processed
!           KFLDXFU : Number of instantaneous fluxes to be post-processed

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-07-24 by R. El Khatib (off-line reproductibility)
!        Modified : 95-10-30 by M.Hamrud (Changed CLCONF format)
!        Modified : 95-11-21 by R. El Khatib (buffers for off-line reproductibility)
!        Modified : 96-07-19 by R. El Khatib (clean up call to maxgpfv)
!        Modified : 96-08-06 by R. El Khatib (preprocessing of precipitation fields)
!        Modified : K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-08-15 by N. Wedi (LDLAG)
!        Modified : 98-01-28 by R. El Khatib (Modularity : PREGPFPOS)
!        Modified : 98-09-11 by R. El Khatib (modify fluxes only if LFPOSHOR)
!        Modified : 98-09-16 by G. Radnoti   ezone computations
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*9 CLCONF

      LLPHY=(KFLDPHY.GT.0).AND.LDPHYX
      LLXFU=(KFLDXFU.GT.0).AND.LDRQPHYX.AND.LDPHYX
      LLCFU=(KFLDCFU.GT.0).AND.LDRQCFU.AND.LDCFU

      IF (LLPHY.OR.LLXFU.OR.LLCFU) THEN


!*       1. SAVE MODEL GRID-POINT DATA AND PACK CURRENT DATA 
!           ------------------------------------------------

        IF (NSTOP.GT.0.AND..NOT.LFPART2) THEN
          LLLPHY=.TRUE.
          LLBEFORE=.TRUE.
          CALL PREGPFPOS(LLBEFORE,LLLPHY,LLXFU,LLCFU)
        ENDIF    


!*       2. MODIFY PRECIPITATIONS FIELDS
!           ----------------------------

        IF (LFPOSHOR) THEN
          IF (LLCFU) THEN
            CALL FPMODCFU
          ENDIF
          IF (LLXFU) THEN
            CALL FPMODXFU
          ENDIF
        ENDIF


!*       3. PRINT OUT DIMENSIONS
!           --------------------

        IF (LTRACEFP) THEN
          WRITE(UNIT=NULOUT,FMT='('' GRIDFPOS PRINTS OUT '')')
          WRITE(UNIT=NULOUT,FMT='('' KFLDPHY = '',I4,'' KFLDCFU = '',
     &         I4,'' KFLDXFU = '',I4)') KFLDPHY,KFLDCFU,KFLDXFU
        ENDIF


!*       4. COMPUTE MAX. VALUES RELATED TO SOIL MOISTURE
!           --------------------------------------------

!*       4.1 COMPUTE INPUT MAX. VALUES RELATED TO SOIL MOISTURE

        IF (LMPHYS) THEN
          CALL MAXGPFV(MWRENU0,WSXI)
          CALL MAXGPFV(MQLINU0,WDXI)
        ELSE
!  not used ...
          WSXI=1.0
          WDXI=1.0
          ZWCXI=1.0
        ENDIF  


!*       4.2 COMPUTE OUTPUT MAX. VALUES RELATED TO SOIL MOISTURE

        IF (WSXO.EQ.-999.) THEN
          LLVALS=.FALSE.
          WSXO=WSXI
        ELSE
          LLVALS=.TRUE.
        ENDIF
        IF (WDXO.EQ.-999.) THEN
          LLVALD=.FALSE.
          WDXO=WDXI
        ELSE
          LLVALD=.TRUE.
        ENDIF
        IF (LEPHYS.AND.WCXO.EQ.-999.) THEN
          LLVALC=.FALSE.
          WCXO=ZWCXI
        ELSE
          LLVALC=.TRUE.
        ENDIF


!*       5. ALLOCATE BUFFER
!           ---------------

        IF (NFPPHYB.LT.KFLDPHY+KFLDXFU+KFLDCFU) THEN
          CALL ABOR1(' GRIDFPOS : OVERFLOW IS EXPECTED ON GPFPBUF !')
        ELSE
          ALLOCATE(GPFPBUF(NLENPFPBL))
          IF (LALLOPR) THEN
            WRITE(NULOUT,9990) 'GPFPBUF  ',SIZE(GPFPBUF),SHAPE(GPFPBUF)
          ENDIF
          IF (LFPEZO) THEN
            ALLOCATE(GFPAUXBUF(NLENAUXFPBL))
            IF (LALLOPR) THEN
              WRITE(NULOUT,9990) 'GFPAUXBUF ',SIZE(GFPAUXBUF),
     &        SHAPE(GFPAUXBUF)
            ENDIF
          ENDIF
        ENDIF

!*       6. PERFORM POST-PROCESSING
!           -----------------------

        CLCONF(1:9)='0000P0000'
        CALL SCAN2H(CLCONF)
        IF (LFPEZO) THEN
          CALL FPEZO2H(CLCONF(5:5))
        ENDIF        
        IF(LARPEGEF) THEN
          CALL WRHFP('I')
        ELSE
          IF( LDLAG ) THEN
            CALL WRMLFPL('I')
          ELSE
            CALL WRMLFP('I')
          ENDIF
        ENDIF


!*       7. RELEASE BUFFER
!           --------------

        DEALLOCATE(GPFPBUF)
        IF (LALLOPR) THEN
          WRITE(NULOUT,9991) 'GPFPBUF  '
        ENDIF 
        IF (LFPEZO) THEN
          DEALLOCATE(GFPAUXBUF)
          IF (LALLOPR) THEN
            WRITE(NULOUT,9991) 'GFPAUXBUF'
          ENDIF
        ENDIF


!*       8. RESET MAX. VALUES RELATED TO SOIL MOISTURE
!           ------------------------------------------

        IF (.NOT.LLVALS) THEN
          WSXO=-999.
        ENDIF
        IF (.NOT.LLVALD) THEN
          WDXO=-999.
        ENDIF
        IF (LEPHYS) THEN
          IF (.NOT.LLVALC) THEN
            WCXO=-999.
          ENDIF
        ENDIF


!*       9. RECOVER MODEL GRID-POINT DATA
!           -----------------------------

        IF (NSTOP.GT.0.AND..NOT.LFPART2) THEN
          LLLPHY=.TRUE.
          LLBEFORE=.FALSE.
          CALL PREGPFPOS(LLBEFORE,LLLPHY,LLXFU,LLCFU)
        ENDIF    

      ENDIF
! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

      RETURN
      END SUBROUTINE GRIDFPOS
