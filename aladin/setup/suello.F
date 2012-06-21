      SUBROUTINE SUELLO

!**** *SUELLO * - Routine to allocate space for ALADIN variables

!     Purpose.
!     --------





!**   Interface.
!     ----------
!        *CALL* *SUELLO*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------

!     Externals.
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
!        V. Ducrocq (92-07-06) allocate memory for coupling variables
!        I. Ihasz   (92-11-12)
!        R. Bubnova (95-02-04) NH variables and cleaning
!        Modified : 95-05-31  F90-LD
!        Modified : 96-02-01  A. Horanyi NESM0 for the reordering of spectral
!                                        arrays
!        Modified : 96-06-03 L.D. : ->AL06
!        Modified : 97-06-20 P. Le Moigne : cleaning multitasking setup
!        Modified : 97-11-10 A. Horanyi: allocation of MVALUE array
!        Modified : 98-11-21 R. El Khatib remove NCPL2MG, NCPL4MG ;
!                      set NCPLM, NCPL2M, NCPL4M, NPME as global adresses
!        Modified : 98-04-01 R. El Khatib replace SPUFP, SPBFP by SPUB, SPVB
!        Modified : 98-12-11 C.Fischer allocate NESPZERO for yemecain
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NFFTCR   ,NPRGPNS  ,LFPOS    ,LNHDYN   ,
     &            LMESSP   ,LRUBC
      USE YOMDIM   , ONLY : NDGLG    ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NPROMA   ,NMSMAX   ,NSMAX    ,NSTALB   ,
     &            NSTAUB   ,NFPXLEV  ,NSPEC2G
      USE YEMDIM   , ONLY : NSECPLG  ,NG3D3    ,NG2D3    ,NGALFU   ,
     &            NGALEF
      USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,
     &            RDIQE    ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE   ,
     &            XKCOEF                                        
      USE YEMFFT   , ONLY : TRIGSE   ,NFAXE    ,TRIGSG   ,NFAXG
      USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,
     &            NCPLM    ,NCPL2N   ,NCPL4N   ,NCPLN    ,RLEPDIN  ,
     &            RLEPINN  ,RLEPDIM  ,RLEPINM  ,NESM0    ,NESRN    ,
     &            NESM0G   ,NPME     ,NPNE     ,MVALUE   ,NESPZERO
      USE YEMSP    , ONLY : SPA1     ,SPUB     ,SPVB
      USE YEMBICU  , ONLY : REPA     ,NFALFA   ,NEAL     ,NNAL     ,NMAL
      USE YEMIOS   , ONLY : GEIOLS
      USE YEMGNHB  , ONLY : NSTAGNB

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------



!*       1.1   FOURIER TRANSFORM - YEMFFT.

      ALLOCATE(TRIGSE(NDGLG*NFFTCR))
      WRITE(NULOUT,9990) 'TRIGSE    ',SIZE(TRIGSE    ),SHAPE(TRIGSE    )
      ALLOCATE(NFAXE(19))
      WRITE(NULOUT,9990) 'NFAXE     ',SIZE(NFAXE     ),SHAPE(NFAXE     )

      ALLOCATE(TRIGSG(NDLON*NFFTCR,NDGSA:NDGEN))
      WRITE(NULOUT,9990) 'TRIGSG   ',SIZE(TRIGSG   ),SHAPE(TRIGSG   )
      ALLOCATE(NFAXG(19,NDGSA:NDGEN))
      WRITE(NULOUT,9990) 'NFAXG    ',SIZE(NFAXG    ),SHAPE(NFAXG    )

!*       1.2   LAPLACE SPACE ARRAYS - YEMLAP.

      ALLOCATE(NCPL2M  (0:NMSMAX))
      WRITE(NULOUT,9990) 'NCPL2M   ',SIZE(NCPL2M   ),SHAPE(NCPL2M   )
      ALLOCATE(NCPL4M  (0:NMSMAX))
      WRITE(NULOUT,9990) 'NCPL4M   ',SIZE(NCPL4M   ),SHAPE(NCPL4M   )
      ALLOCATE(NCPLM  (0:NMSMAX))
      WRITE(NULOUT,9990) 'NCPLM   ',SIZE(NCPLM   ),SHAPE(NCPLM   )
      ALLOCATE(NCPL2N  (0:NSMAX))
      WRITE(NULOUT,9990) 'NCPL2N   ',SIZE(NCPL2N   ),SHAPE(NCPL2N   )
      ALLOCATE(NCPL4N  (0:NSMAX))
      WRITE(NULOUT,9990) 'NCPL4N   ',SIZE(NCPL4N   ),SHAPE(NCPL4N   )
      ALLOCATE(NCPLN  (0:NSMAX))
      WRITE(NULOUT,9990) 'NCPLN   ',SIZE(NCPLN   ),SHAPE(NCPLN   )
      ALLOCATE(RLEPDIN(1:NSECPLG))
      WRITE(NULOUT,9990) 'RLEPDIN ',SIZE(RLEPDIN ),SHAPE(RLEPDIN )
      ALLOCATE(RLEPINN(1:NSECPLG))
      WRITE(NULOUT,9990) 'RLEPINN ',SIZE(RLEPINN ),SHAPE(RLEPINN )
      ALLOCATE(RLEPDIM(1:NSECPLG))
      WRITE(NULOUT,9990) 'RLEPDIM ',SIZE(RLEPDIM ),SHAPE(RLEPDIM )
      ALLOCATE(RLEPINM(1:NSECPLG))
      WRITE(NULOUT,9990) 'RLEPINM ',SIZE(RLEPINM ),SHAPE(RLEPINM )
      ALLOCATE(NESM0  (0:NMSMAX ))
      WRITE(NULOUT,9990) 'NESM0   ',SIZE(NESM0   ),SHAPE(NESM0   )
      ALLOCATE(NESM0G (0:NMSMAX ))
      WRITE(NULOUT,9990) 'NESM0G  ',SIZE(NESM0G  ),SHAPE(NESM0G  )
      ALLOCATE(NESRN  (0:NSMAX ))
      WRITE(NULOUT,9990) 'NESRN   ',SIZE(NESRN   ),SHAPE(NESRN   )
      ALLOCATE(NESPZERO(0:2*(NMSMAX+NSMAX+1)))
      WRITE(NULOUT,9990) 'NESPZERO  ',SIZE(NESPZERO),SHAPE(NESPZERO)
      ALLOCATE(NPME   (0:NMSMAX ))
      WRITE(NULOUT,9990) 'NPME    ',SIZE(NPME    ),SHAPE(NPME    )
      ALLOCATE(NPNE   (0:NSMAX ))
      WRITE(NULOUT,9990) 'NPNE    ',SIZE(NPNE    ),SHAPE(NPNE    )
      ALLOCATE(MVALUE   (NSPEC2G))
      WRITE(NULOUT,9990) 'MVALUE    ',SIZE(MVALUE    ),SHAPE(MVALUE    )

!*       1.3   MEAN SPECTRAL ARRAYS - SPA1
      ALLOCATE(SPA1(MAX(NFLEVG,NFPXLEV),2))
      WRITE(NULOUT,9990) 'SPA1     ',SIZE(SPA1     ),SHAPE(SPA1     )


!*       1.5   DYNAMICS - YEMDYN

      ALLOCATE(SIEHEL(NFLEVG,NFLEVG,NSECPLG))
      WRITE(NULOUT,9990) 'SIEHEL   ',SIZE(SIEHEL   ),SHAPE(SIEHEL   )
      ALLOCATE(RDIVORE(NFLEVG,NSECPLG))
      WRITE(NULOUT,9990) 'RDIVORE  ',SIZE(RDIVORE  ),SHAPE(RDIVORE  )
      ALLOCATE(RDIDIVE(NFLEVG,NSECPLG))
      WRITE(NULOUT,9990) 'RDIDIVE  ',SIZE(RDIDIVE  ),SHAPE(RDIDIVE  )
      ALLOCATE(RDITE  (NFLEVG,NSECPLG))
      WRITE(NULOUT,9990) 'RDITE    ',SIZE(RDITE    ),SHAPE(RDITE    )
      ALLOCATE(RDIQE  (NFLEVG,NSECPLG))
      WRITE(NULOUT,9990) 'RDIQE    ',SIZE(RDIQE    ),SHAPE(RDIQE    )
      IF(LNHDYN) THEN
        ALLOCATE(RDIPDE (NFLEVG,NSECPLG))
        WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
        ALLOCATE(RDIVDE (NFLEVG,NSECPLG))
        WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
      ELSE
        ALLOCATE(RDIPDE (NFLEVG,NSECPLG))
        WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
        ALLOCATE(RDIVDE (NFLEVG,NSECPLG))
        WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
      ENDIF
      ALLOCATE(RDISVE (NFLEVG,NSECPLG))
      WRITE(NULOUT,9990) 'RDISVE   ',SIZE(RDISVE   ),SHAPE(RDISVE   )
      ALLOCATE(RDISPE (NSECPLG))
      WRITE(NULOUT,9990) 'RDISPE   ',SIZE(RDISPE   ),SHAPE(RDISPE   )
      IF(LRUBC) THEN
        ALLOCATE(XKCOEF (NSECPLG))
        WRITE(NULOUT,9990) 'XKCOEF   ',SIZE(XKCOEF   ),SHAPE(XKCOEF   )
      ENDIF

!*       1.6   Relaxation - YEMBICU

      ALLOCATE(NFALFA(NGALFU))
      WRITE(NULOUT,9990) 'NFALFA   ',SIZE(NFALFA   ),SHAPE(NFALFA   )
      ALLOCATE(NEAL   (NGALEF))
      WRITE(NULOUT,9990) 'NEAL     ',SIZE(NEAL     ),SHAPE(NEAL     )
      ALLOCATE(NNAL   (NGALEF))
      WRITE(NULOUT,9990) 'NNAL     ',SIZE(NNAL     ),SHAPE(NNAL     )
      ALLOCATE(NMAL   (NGALEF))
      WRITE(NULOUT,9990) 'NMAL     ',SIZE(NMAL     ),SHAPE(NMAL     )
      ALLOCATE(REPA   (NGALEF))
      WRITE(NULOUT,9990) 'REPA     ',SIZE(REPA     ),SHAPE(REPA     )

!*       1.7   Scan 2 -  YEMGT3B  +  YEMGNHB

      IF (.NOT.LMESSP) THEN
        NSTALB=NDGSA
        NSTAUB=NDGEN
        IF (LNHDYN) THEN
          ALLOCATE(NSTAGNB(NSTALB:NSTAUB))
          WRITE(NULOUT,9990) 'NSTAGNB  ',SIZE(NSTAGNB  ),
     &     SHAPE(NSTAGNB  )
        ENDIF
      ELSE
        NSTALB=1
        NSTAUB=NPRGPNS+1
        IF (LNHDYN) THEN
          ALLOCATE(NSTAGNB(NSTALB:NSTAUB))
          WRITE(NULOUT,9990) 'NSTAGNB  ',SIZE(NSTAGNB  ),
     &     SHAPE(NSTAGNB  )
        ENDIF
      ENDIF

!*       1.8   IO SCHEME -GEIOLS

      ALLOCATE(GEIOLS(NPROMA,NG3D3*NFLEVG+NG2D3))
      WRITE(NULOUT,9990) 'GEIOLS   ',SIZE(GEIOLS   ),SHAPE(GEIOLS   )

!     ------------------------------------------------------------------

!*       2.    COMPUTES ABSOLUTE ADDRESS
!              --------------------------



!*       2.1   MEAN SPECTRAL ARRAYS


      SPUB => SPA1(1:MAX(NFLEVG,NFPXLEV),1)
      SPVB => SPA1(1:MAX(NFLEVG,NFPXLEV),2)

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUELLO
