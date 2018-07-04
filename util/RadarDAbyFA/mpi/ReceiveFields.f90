        subroutine ReceiveFields

        use mod_kons,  only : jpim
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

        integer(kind=jpim)  :: i1, i2, j1, j2, id, jd, iirdn, jtsk, tag, count, ierror
! do not remoce this!
        logical :: lprint=.TRUE.

        ierror=0

        SELECT CASE (mytask)

        CASE ( 0 )

        nrecvradars=0

        RECVMPI : do iirdn=1,nradars

        jtsk=iirdn-1

        if ( ibuf3(jtsk*9+1) == 0 ) cycle

        if ( jtsk == mytask ) then

        GMVPTF5(imn:imx,jmn:jmx,1:nlevmod) = PTF5(1:idim,1:jdim,1:nlevmod)
        GMVPQF5(imn:imx,jmn:jmx,1:nlevmod) = PQF5(1:idim,1:jdim,1:nlevmod)
        GMVPUF5(imn:imx,jmn:jmx,1:nlevmod) = PUF5(1:idim,1:jdim,1:nlevmod)
        GMVPVF5(imn:imx,jmn:jmx,1:nlevmod) = PVF5(1:idim,1:jdim,1:nlevmod)

        if ( lhydro ) then
        GMVPCLWF5(imn:imx,jmn:jmx,1:nlevmod) = PCLWF5(1:idim,1:jdim,1:nlevmod)
        GMVPCIWF5(imn:imx,jmn:jmx,1:nlevmod) = PCIWF5(1:idim,1:jdim,1:nlevmod)
        GMVPRWF5(imn:imx,jmn:jmx,1:nlevmod)  = PRWF5(1:idim,1:jdim,1:nlevmod)
        GMVPGWF5(imn:imx,jmn:jmx,1:nlevmod)  = PGWF5(1:idim,1:jdim,1:nlevmod)
        GMVPSWF5(imn:imx,jmn:jmx,1:nlevmod)  = PSWF5(1:idim,1:jdim,1:nlevmod)
        endif

        cycle RECVMPI

        endif
 
        nrecvradars=nrecvradars+1

        i1=ibuf3(jtsk*9+2)
        i2=ibuf3(jtsk*9+3)
        j1=ibuf3(jtsk*9+4)
        j2=ibuf3(jtsk*9+5)
        id=ibuf3(jtsk*9+6)
        jd=ibuf3(jtsk*9+7)

        tag=2000+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPTF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2050+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPQF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2100+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPUF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)


        tag=2150+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPVF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)


        if ( lhydro ) then

        tag=2200+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2250+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2300+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPSWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2350+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPRWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2400+jtsk
        count=id*jd*nlevmod
        call MPI_RECV(GMVPGWF5(i1:i2,j1:j2,1:nlevmod),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        endif

        if ( lprint ) then

        write(nout(myproc),*) &
        'GMVPTF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPTF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPTF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPTF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPTF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPTF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPQF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPQF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPQF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPQF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPQF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPQF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPUF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPUF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPUF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPUF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPUF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPUF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPVF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPVF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPVF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPVF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPVF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPVF5(i1:i2,j1:j2,1:nlevmod))

        if ( lhydro ) then

        write(nout(myproc),*) &
        'GMVPCLWF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPCLWF5(i1:i2,j1:j2,1:nlevmod))
 
        write(nout(myproc),*) &
        'GMVPCIWF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPCIWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPSWF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPSWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPSWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPSWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPSWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPSWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPRWF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPRWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPRWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPRWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPRWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPRWF5(i1:i2,j1:j2,1:nlevmod))

        write(nout(myproc),*) &
        'GMVPGWF5 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVPGWF5(i1:i2,j1:j2,1:nlevmod)),' maxloc ',maxloc(GMVPGWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(GMVPGWF5(i1:i2,j1:j2,1:nlevmod)),' minloc ',minloc(GMVPGWF5(i1:i2,j1:j2,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(GMVPGWF5(i1:i2,j1:j2,1:nlevmod))

        endif

        endif 

        enddo RECVMPI

        CASE ( 1: )

        tag=1000+mytask
        count=idim*jdim
        call MPI_RECV(PORO(1:idim,1:jdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1050+mytask
        count=idim*jdim
        call MPI_RECV(PPS(1:idim,1:jdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1100+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PTF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1150+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PQF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1200+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PUF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1250+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PVF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        if ( lhydro ) then

        tag=1300+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PCLWF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1350+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PCIWF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1400+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PSWF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1450+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PRWF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1500+mytask
        count=nlevmod*idim*jdim
        call MPI_RECV(PGWF5o(1:idim,1:jdim,1:nlevmod),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        endif

        if ( lprint ) then

        write(nout(myproc),*) &
        'PORO @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PORO(1:idim,1:jdim)),' maxloc ',maxloc(PORO(1:idim,1:jdim))
        write(nout(myproc),*) ' min=',minval(PORO(1:idim,1:jdim)),' minloc ',minloc(PORO(1:idim,1:jdim))
        write(nout(myproc),*) ' sum=',sum(PORO(1:idim,1:jdim))

        write(nout(myproc),*) &
        'PPS @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(PPS(1:idim,1:jdim)),' maxloc ',maxloc(PPS(1:idim,1:jdim))
        write(nout(myproc),*) ' min=',minval(PPS(1:idim,1:jdim)),' minloc ',minloc(PPS(1:idim,1:jdim))
        write(nout(myproc),*) ' sum=',sum(PPS(1:idim,1:jdim))

        write(nout(myproc),*) &
        'PTF5o @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PTF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PTF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PTF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PTF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PTF5o(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PQF5o @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PQF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PQF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PQF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PQF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PQF5o(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PUF5o @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PUF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PUF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PUF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PUF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PUF5o(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PVF5o @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PVF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PVF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PVF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PVF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PVF5o(1:idim,1:jdim,1:nlevmod))

        if ( lhydro ) then

        write(nout(myproc),*) &
        'PCLWF5o @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PCLWF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PCLWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PCLWF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PCLWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PCLWF5o(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PCIWF5o @task ',mytask,' from task 0'
        write(nout(myproc),*) ' max=',maxval(PCIWF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PCIWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PCIWF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PCIWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PCIWF5o(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PSWF5o @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(PSWF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PSWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PSWF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PSWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PSWF5o(1:idim,1:jdim,1:nlevmod))

        write(nout(myproc),*) &
        'PRWF5o @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(PRWF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PRWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PRWF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PRWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PRWF5o(1:idim,1:jdim,1:nlevmod))
 
        write(nout(myproc),*) &
        'PGWF5o @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(PGWF5o(1:idim,1:jdim,1:nlevmod)),' maxloc ',maxloc(PGWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' min=',minval(PGWF5o(1:idim,1:jdim,1:nlevmod)),' minloc ',minloc(PGWF5o(1:idim,1:jdim,1:nlevmod))
        write(nout(myproc),*) ' sum=',sum(PGWF5o(1:idim,1:jdim,1:nlevmod))
 
        endif

        endif

        END SELECT

        if ( lprint ) call flush(nout(myproc))

        end subroutine ReceiveFields
