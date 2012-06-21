      subroutine tnewt (px,pcost,pg,kn,knitout,knsmout,knitin,
     &                  simul,prosca,ctonb,ctcab,kdone,preduc,pdx,pdf1,
     &                  kmp,kinfo,ktbmin)


      USE YOMLUN   , ONLY : NULOUT
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOPHLC   , ONLY : LSPHLC
      USE YOMCOSJO , ONLY : LVARQCG  ,LQSCATT
      USE YOMVAR   , ONLY : LAVCGL
      USE YOMTNEWT , ONLY : MEMTN    ,GFULL    ,GFIRST   ,XFIRST
      USE YOMIOMI  , ONLY : NMUPD    ,LINMEM
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE

      TYPE (distributed_vector), INTENT(INOUT) :: px,pg
      REAL,                      INTENT(INOUT) :: pcost, pdx, pdf1
      REAL,                      INTENT(IN)    :: preduc
      INTEGER,                   INTENT(IN)    :: kn, knitout, knitin
      INTEGER,                   INTENT(INOUT) :: knsmout, kmp, kinfo,
     &                                            ktbmin(5)
      INTEGER,                   INTENT(OUT)   :: kdone

      REAL zrm1, zrm2
      parameter (zrm1=0.0001,zrm2=0.9)

      INTEGER j, inmupd, jupd, imode, ismout, imem, ipair, itdone, io,
     &        isimdone, itout, idum, impres, imoderl

      REAL zepsg, zr1, zt, ztmin, ztmax, zdtgam, zcost

      TYPE (distributed_vector) :: zumem(MIN(MEMTN,knitout))
      TYPE (distributed_vector) :: zvmem(MIN(MEMTN,knitout))
      TYPE (distributed_vector) :: zg,zxold,zgold,zd,
     &                             zwork1,zwork2,zdiag,
     &                             zybar(nmupd),zsbar(nmupd)

      external simul,prosca,ctonb,ctcab

      WRITE (NULOUT,*) 'truncN: # outer iterations =',knitout
      WRITE (NULOUT,*) 'truncN: # outer simulations=',knsmout
      WRITE (NULOUT,*) 'truncN: # inner iterations =',knitin
      WRITE (NULOUT,*) 'truncN: outer level memory =',MEMTN
      WRITE (NULOUT,*) 'truncN: norm reduction =',preduc

      CALL ALLOCATE_VECTOR (gfull,kn)
      CALL ALLOCATE_VECTOR (gfirst,kn)
      CALL ALLOCATE_VECTOR (xfirst,kn)

      DO J=1,MIN(MEMTN,kNITOUT)
        CALL ALLOCATE_VECTOR(zumem(J),kn)
        CALL ALLOCATE_VECTOR(zvmem(J),kn)
      ENDDO

      CALL ALLOCATE_VECTOR(zg,kn)
      CALL ALLOCATE_VECTOR(zxold,kn)
      CALL ALLOCATE_VECTOR(zgold,kn)
      CALL ALLOCATE_VECTOR(zd,kn)
      CALL ALLOCATE_VECTOR(zwork1,kn)
      CALL ALLOCATE_VECTOR(zwork2,kn)
      CALL ALLOCATE_VECTOR(zdiag,kn)
 
      IF (LINMEM) THEN
        INMUPD=NMUPD
      ELSE
        INMUPD=1
      ENDIF

      do jupd=1,inmupd
        CALL ALLOCATE_VECTOR(zybar(jupd),kn)
        CALL ALLOCATE_VECTOR(zsbar(jupd),kn)
      enddo

      imode = kINFO

      ismout = 1
      kdone  = 0
      imem   = 0
      DO itout=1,knitout
        WRITE (NULOUT,*) 'truncN: start of outer iteration ',itout

        call CTONB (kn,px,zxold)
        call CTONB (kn,pg,zgold)

!--- apply the right hand BFGS matrix to the full gradient

        call CTONB (kn,pg,zwork2)

        ipair = imem
        DO j=1,MIN(itout-1,MEMTN)
          zwork1 = zvmem(ipair)
          zwork2%local(:) = zwork2%local(:)
     &               +zwork1%local(:)*DOT_PRODUCT(zwork2,zumem(ipair))
          ipair = ipair-1
          if (ipair.eq.0) ipair=ipair+MEMTN
        ENDDO

        call CTCAB (kn,zwork2,gfull)

!--- calculate the simplified gradient at the starting point

        xfirst%local(:) = px%local(:)
        gfirst%local(:) = gfull%local(:)
        call simplify (.true.)
        call simul (idum,kn,px,zcost,zg,itout)
        gfirst%local(:) = zg%local(:)

!--- minimize the simplified system

        zd%local(:) = px%local(:)
        zg%local(:) = gfull%local(:)
        itdone   = knitin
        isimdone = knitin
        zepsg = preduc
        kINFO = imode
        io = NULOUT

        CALL M1QN3(simul,prosca,ctonb,ctcab,kn,zd,zcost,zg,pDX,
     &             pDF1,zepsg,kMP,IO,kINFO,itdone,isimdone,kTBMIN,
     &             nmupd,inmupd,zdiag,zybar,zsbar)
        WRITE(UNIT=NULOUT,FMT='('' OUTPUT MODE OF M1QN3 '',I6)') kINFO

!--- apply the left hand BFGS matrix to get the descent direction

        zd%local(:) = zd%local(:)-px%local(:)

        call CTONB (kn,zd,zwork2)

        DO j=1,MIN(itout-1,MEMTN)
          ipair=1+MOD(ipair,MEMTN)
          zwork1 = zumem(ipair)
          zwork2%local(:) = zwork2%local(:)
     &               +zwork1%local(:)*DOT_PRODUCT(zwork2,zvmem(ipair))
        ENDDO

        call CTCAB (kn,zwork2,zd)

        if (ipair.ne.imem) call ABOR1 ('tnewt: ipair.ne.imem')

        WRITE (NULOUT,*) 'truncN: determined descent direction'

        call prosca (kn,zd,pg,zr1)
        if (zr1.ge.0.) then
          WRITE (NULOUT,*) 'ERROR in truncN: zd not a descent direction'
          EXIT
        endif

        pDF1 = min (0.5,(pcost-zcost)/itdone)
        if (mod(imode/2,2) .eq.0) imode = imode+2

!--- line search along px(:)+tau*zd(:) to find an acceptable point

        ztmax = 1e20
        zwork1%local(:) = ABS(zd%local(:))
        ztmin = 1e-7/MAXVAL(zwork1)
        zt    = 1.
        impres = 0
        call simplify (.false.)

        WRITE (NULOUT,*) 'truncN: start of line search'
        WRITE (NULOUT,*) 'truncN: ismout=',ismout
        WRITE (NULOUT,*) 'truncN: knsmout=',knsmout

        io = NULOUT

        call mlis0 (kn,simul,prosca,px,pcost,zr1,zt,ztmin,ztmax,zd,pg,
     &              zrm2,zrm1,impres,io,imoderl,ismout,knsmout,zg,
     &              itout,zwork1)
        WRITE (NULOUT,*) 'cost after line search=',pcost,' t=',zt
        if (imoderl.ne.0) THEN
          WRITE (NULOUT,*) 'truncN: line search failed mode: ',imoderl
          EXIT
        endif

!--- save the vectors for the BFGS matrix

        if (MEMTN.GT.0) then
          imem = 1 + MOD(imem,MEMTN)
          call CTONB (kn,px,zwork1)
          call CTONB (kn,pg,zwork2)
          zwork1%local(:) = zwork1%local(:) - zxold%local(:)
          zwork2%local(:) = zwork2%local(:) - zgold%local(:)
          zdtgam = DOT_PRODUCT (zwork2,zwork1)
 
          zumem(imem) = zwork1/zdtgam
 
          zwork1%local(:) = -zgold%local(:)*SQRT(-zt*zdtgam
     &                              /DOT_PRODUCT(zwork1,zgold))
     &               -zwork2%local(:)
          zvmem(imem) = zwork1
        endif

        kdone = kdone+1
      ENDDO

      do jupd=inmupd,1,-1
        CALL DEALLOCATE_VECTOR(zybar(jupd))
        CALL DEALLOCATE_VECTOR(zsbar(jupd))
      enddo

      CALL DEALLOCATE_VECTOR(zdiag)
      CALL DEALLOCATE_VECTOR(zwork2)
      CALL DEALLOCATE_VECTOR(zwork1)
      CALL DEALLOCATE_VECTOR(zd)
      CALL DEALLOCATE_VECTOR(zgold)
      CALL DEALLOCATE_VECTOR(zxold)
      CALL DEALLOCATE_VECTOR(zg)

      DO J=MIN(MEMTN,kNITOUT),1,-1
        CALL DEALLOCATE_VECTOR(zumem(J))
        CALL DEALLOCATE_VECTOR(zvmem(J))
      ENDDO

      CALL DEALLOCATE_VECTOR (gfull)
      CALL DEALLOCATE_VECTOR (gfirst)
      CALL DEALLOCATE_VECTOR (xfirst)

      return
      end
