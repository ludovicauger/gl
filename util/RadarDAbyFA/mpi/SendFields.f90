        subroutine SendFields

        use mod_kons,  only : jpim, jprb
        use mod_nml,   only : lhydro, nradars, radarnames  
        use mod_radar, only : jmn, jmx, imn, imx, idim, jdim  
        use mod_domain, only : nlevmod, GMVPORO, GMVPPS, GMVPTF5, GMVPQF5, GMVPUF5, GMVPVF5, &
                                        GMVPCLWF5, GMVPCIWF5, GMVPRWF5, GMVPGWF5, GMVPSWF5 

        use mod_flds, only : PORO, PPS, & 
                             PTF5o, PQF5o, PUF5o, PVF5o, PCLWF5o, PCIWF5o, PRWF5o, PGWF5o, PSWF5o, &
                             PTF5,  PQF5,  PUF5,  PVF5,  PCLWF5,  PCIWF5,  PRWF5,  PGWF5,  PSWF5

        use mod_mpi
        use mod_luio, only : nout

        implicit none

        integer(kind=jpim) :: iirdn, jtsk, count, tag, ierror, i1, i2, j1, j2, id, jd 
        logical :: lprint=.TRUE.

        ierror=0

        SELECT CASE ( mytask ) 

        CASE ( 0 )

        nsentradars=0

        SENDMPI : do iirdn=1,nradars

        jtsk=iirdn-1

        if ( ibuf3(jtsk*9+1) == 0 ) cycle

        if ( jtsk == mytask ) then

        PORO(1:idim,1:jdim)            = GMVPORO(imn:imx,jmn:jmx)
        PPS(1:idim,1:jdim)             = GMVPPS(imn:imx,jmn:jmx)
        PTF5o(1:idim,1:jdim,1:nlevmod) = GMVPTF5(imn:imx,jmn:jmx,1:nlevmod)
        PQF5o(1:idim,1:jdim,1:nlevmod) = GMVPQF5(imn:imx,jmn:jmx,1:nlevmod)
        PUF5o(1:idim,1:jdim,1:nlevmod) = GMVPUF5(imn:imx,jmn:jmx,1:nlevmod)
        PVF5o(1:idim,1:jdim,1:nlevmod) = GMVPVF5(imn:imx,jmn:jmx,1:nlevmod)

        if ( lhydro ) then
        PCLWF5o(1:idim,1:jdim,1:nlevmod)=GMVPCLWF5(imn:imx,jmn:jmx,1:nlevmod)
        PCIWF5o(1:idim,1:jdim,1:nlevmod)=GMVPCIWF5(imn:imx,jmn:jmx,1:nlevmod)
        PRWF5o(1:idim,1:jdim,1:nlevmod) =GMVPRWF5(imn:imx,jmn:jmx,1:nlevmod)
        PGWF5o(1:idim,1:jdim,1:nlevmod) =GMVPGWF5(imn:imx,jmn:jmx,1:nlevmod)
        PSWF5o(1:idim,1:jdim,1:nlevmod) =GMVPSWF5(imn:imx,jmn:jmx,1:nlevmod)
        endif

        cycle SENDMPI 

        endif

        nsentradars=nsentradars+1

        i1=ibuf3(jtsk*9+2)
        i2=ibuf3(jtsk*9+3)
        j1=ibuf3(jtsk*9+4)
        j2=ibuf3(jtsk*9+5)
        id=ibuf3(jtsk*9+6)
        jd=ibuf3(jtsk*9+7)

        tag=1000+jtsk
        count=id*jd
        call MPI_SEND(GMVPORO(i1:i2,j1:j2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1050+jtsk
        count=id*jd
        call MPI_SEND(GMVPPS(i1:i2,j1:j2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1100+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPTF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1150+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPQF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1200+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPUF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1250+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPVF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        if ( lhydro ) then

        tag=1300+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1350+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1400+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPSWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1450+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPRWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        tag=1500+jtsk
        count=id*jd*nlevmod
        call MPI_SEND(GMVPGWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

        endif

        if ( lprint ) then

        write(nout(myproc),*) &
        'GMVPORO @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPORO(i1:i2,j1:j2)),' maxloc ',maxloc(GMVPORO(i1:i2,j1:j2))
        write(nout(myproc),*) ' min=',minval(GMVPORO(i1:i2,j1:j2)),' minloc ',minloc(GMVPORO(i1:i2,j1:j2))
        write(nout(myproc),*) ' sum=',sum(GMVPORO(i1:i2,j1:j2))

        write(nout(myproc),*) &
        'GMVPPS @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPPS(i1:i2,j1:j2)),' maxloc ',maxloc(GMVPPS(i1:i2,j1:j2))
        write(nout(myproc),*) ' min=',minval(GMVPPS(i1:i2,j1:j2)),' minloc ',minloc(GMVPPS(i1:i2,j1:j2))
        write(nout(myproc),*) ' sum=',sum(GMVPPS(i1:i2,j1:j2))

        write(nout(myproc),*) &
        'GMVPTF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPTF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPTF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPTF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPTF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPTF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPQF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPQF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPQF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPQF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPQF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPQF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPUF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPUF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPUF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPUF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPUF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPUF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPVF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPVF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPVF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPVF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPVF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPVF5(i1:i2,j1:j2,1:nlevmod))

        if ( lhydro ) then

        write(nout(myproc),*) &
        'GMVPCLWF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPCIWF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPSWF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPSWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPSWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPSWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPSWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPSWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPRWF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPRWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPRWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPRWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPRWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPRWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPGWF5 @task 0 sent to task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPGWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPGWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPGWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPGWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPGWF5(i1:i2,j1:j2,1:nlevmod))

        endif

        endif

        enddo SENDMPI

        CASE ( 1: )

        tag=2000+mytask
        count=idim*jdim*nlevmod 
        call MPI_SEND(PTF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2050+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PQF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2100+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PUF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2150+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PVF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        if ( lhydro ) then

        tag=2200+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PCLWF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2250+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PCIWF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2300+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PSWF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2350+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PRWF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        tag=2400+mytask
        count=idim*jdim*nlevmod
        call MPI_SEND(PGWF5(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        endif

        if ( lprint ) then

        write(nout(myproc),*) &
        'PTF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PTF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PTF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PTF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PTF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PTF5(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PQF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PQF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PQF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PQF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PQF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PQF5(1:idim,1:jdim,1:nlevmod))
 
        write(nout(myproc),*) &
        'PUF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PUF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PUF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PUF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PUF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PUF5(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PVF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PVF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PVF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PVF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PVF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PVF5(1:idim,1:jdim,1:nlevmod))

        if ( lhydro ) then

        write(nout(myproc),*) &
        'PCLWF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PCLWF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PCLWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PCLWF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PCLWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PCLWF5(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PCIWF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PCIWF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PCIWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PCIWF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PCIWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PCIWF5(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PSWF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PSWF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PSWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PSWF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PSWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PSWF5(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PRWF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PRWF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PRWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PRWF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PRWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PRWF5(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PGWF5 @task ',mytask,' sent to task 0'
        write(nout(myproc),*) ' max=',maxval(PGWF5(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PGWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PGWF5(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PGWF5(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PGWF5(1:idim,1:jdim,1:nlevmod))

        endif

        endif

        END SELECT

        if ( lprint ) call flush(nout(myproc))

        end subroutine SendFields
