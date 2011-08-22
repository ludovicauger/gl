      subroutine integr_weights(nhor,nlev_in,nlev_out,
     x                          logp_full_in,logp_half_in,
     x                          logp_full_out,logp_half_out,
     x                          maxlev_ilev,
     x                          mlev_out,ilev_out,weights_out)
c
      use glkind, only: jpim,jprb
      implicit none
c
      integer(kind=jpim) nhor,nlev_in,nlev_out
      real(kind=jprb)   logp_full_in(nhor,nlev_in),
     x       logp_half_in(nhor,nlev_in+1)
      real(kind=jprb)  logp_full_out(nhor,nlev_out),
     x      logp_half_out(nhor,nlev_out+1)
      integer(kind=jpim) maxlev_ilev
      integer(kind=jpim) mlev_out(nhor,nlev_out),
     x        ilev_out(nhor,nlev_out,maxlev_ilev) 
      real(kind=jprb) weights_out(nhor,nlev_out,maxlev_ilev)
c
c-------------------------------------------------------------------------------
c
      integer(kind=jpim) jhor,jlev_out,jlev_in,klev
      real(kind=jprb) logp_up_out,logp_dn_out,logp_up_in,logp_dn_in
      logical l_infl_middle,l_infl_above,l_infl_below
      real(kind=jprb) wgt_middle,wgt_above,wgt_below,logp_ave_layer
      logical l_added
c
c-------------------------------------------------------------------------------
c
      mlev_out(:,:)      = 0
      ilev_out(:,:,:)    = 0
      weights_out(:,:,:) = 0._jprb
c
      do jhor=1,nhor
c
         do jlev_out=1,nlev_out
c
            logp_up_out = logp_half_out(jhor,jlev_out)
            logp_dn_out = logp_half_out(jhor,jlev_out+1)
c
            do jlev_in=1,nlev_in
c
               l_infl_middle = .false.
               l_infl_above  = .false.
               l_infl_below  = .false.
c
               logp_up_in = logp_half_in(jhor,jlev_in)
               logp_dn_in = logp_half_in(jhor,jlev_in+1)
c
c-------------------------------------------------------------------------------
c
c  Case I : Extrapolation downwards
c
               if( jlev_in.eq.nlev_in .and. 
     x             logp_up_out.ge.logp_dn_in      ) then
c
                  l_infl_middle = .true.
                  wgt_middle         = 1._jprb
c
c-------------------------------------------------------------------------------
c
c  Case II: Extrapolation upwards
c
               else if( jlev_in .eq. 1 .and.
     x                  logp_dn_out.le.logp_up_in ) then
c
                  l_infl_middle = .true.
                  wgt_middle         = 1._jprb
c
c-------------------------------------------------------------------------------
c
c  Case III:  Input layer completely inside output layer
c
               else if( logp_up_in.ge.logp_up_out .and.
     x                  logp_dn_in.le.logp_dn_out      ) then
c
                  l_infl_middle = .true.
                  wgt_middle = 
     x                  ( logp_dn_in  - logp_up_in  )/
     x                  ( logp_dn_out - logp_up_out )
                  if( jlev_in .eq. 1 ) then
                     wgt_middle = wgt_middle +
     x                  ( logp_up_in  - logp_up_out )/
     x                  ( logp_dn_out - logp_up_out )
                  else if( jlev_in.eq.nlev_in ) then
                     wgt_middle = wgt_middle +
     x                  ( logp_dn_out - logp_dn_in  )/
     x                  ( logp_dn_out - logp_up_out )
                  end if
c
c-------------------------------------------------------------------------------
c
c  Case IV:   Output layer completely inside input layer
c
               else if( logp_up_in.le.logp_up_out .and.
     x                  logp_dn_in.ge.logp_dn_out      ) then
c
                  l_infl_middle = .true.
                  if( logp_full_out(jhor,jlev_out).lt.
     x                logp_full_in(jhor,jlev_in)       ) then
                     if( jlev_in .eq. 1 ) then
                        wgt_middle = 1._jprb
                     else
                        wgt_middle = 
     x                        ( logp_full_out(jhor,jlev_out) -
     x                          logp_full_in(jhor,jlev_in-1)  )/
     x                        ( logp_full_in(jhor,jlev_in) -
     x                          logp_full_in(jhor,jlev_in-1)  )
                        l_infl_above = .true.
                        wgt_above = 
     x                        ( logp_full_in(jhor,jlev_in) - 
     x                          logp_full_out(jhor,jlev_out)  )/
     x                        ( logp_full_in(jhor,jlev_in) -
     x                          logp_full_in(jhor,jlev_in-1)  )
                     end if
                  else
                     if( jlev_in.eq.nlev_in ) then
                        wgt_middle = 1._jprb
                     else
                        wgt_middle = 
     x                        ( logp_full_in(jhor,jlev_in+1) -
     x                          logp_full_out(jhor,jlev_out) )/
     x                        ( logp_full_in(jhor,jlev_in+1) -
     x                          logp_full_in(jhor,jlev_in)   )
                        l_infl_below = .true.
                        wgt_below =
     x                        ( logp_full_out(jhor,jlev_out) -
     x                          logp_full_in(jhor,jlev_in)   )/
     x                        ( logp_full_in(jhor,jlev_in+1) -
     x                          logp_full_in(jhor,jlev_in)   )
                     end if
                  end if
c
c-------------------------------------------------------------------------------
c
c  Case V:    Input layer covers upper part of output layer and
c             lower part of next output layer above. Possibly also
c             the input layer below covers the rest of the
c             output layer.
c
               else if( logp_up_in.le.logp_up_out .and.
     x                  logp_dn_in.gt.logp_up_out .and.
     x                  logp_dn_in.le.logp_dn_out ) then
c
                  l_infl_middle = .true.
                  logp_ave_layer =  0.5_jprb*( logp_up_out +
     x                                    logp_dn_in    )  
c
                  if( logp_ave_layer.lt.
     x                     logp_full_in(jhor,jlev_in) ) then
                     if( jlev_in .eq. 1 ) then
                        wgt_middle = 
     x                        (logp_dn_in - logp_up_out  )/
     x                        (logp_dn_out - logp_up_out )
                     else
                        wgt_middle = 
     x                        (logp_dn_in - logp_up_out     )/
     x                        (logp_dn_out - logp_up_out    )*
     x                        (logp_ave_layer -
     x                         logp_full_in(jhor,jlev_in-1) )/
     x                        (logp_full_in(jhor,jlev_in) -
     x                         logp_full_in(jhor,jlev_in-1) )
                        l_infl_above = .true.
                        wgt_above = 
     x                        (logp_dn_in - logp_up_out     )/
     x                        (logp_dn_out - logp_up_out    )*
     x                        (logp_full_in(jhor,jlev_in) -
     x                         logp_ave_layer               )/
     x                        (logp_full_in(jhor,jlev_in) -
     x                         logp_full_in(jhor,jlev_in-1) )
                     end if
                  else
                     if( jlev_in.eq.nlev_in ) then
                        wgt_middle = 
     x                        (logp_dn_in - logp_up_out    )/
     x                        (logp_dn_out  - logp_up_out  )
                     else
                        wgt_middle = 
     x                        (logp_dn_in - logp_up_out    )/
     x                        (logp_dn_out - logp_up_out   )*
     x                        (logp_full_in(jhor,jlev_in+1)-
     x                         logp_ave_layer              )/
     x                        (logp_full_in(jhor,jlev_in+1)-
     x                         logp_full_in(jhor,jlev_in)  )
                        l_infl_below = .true.
                        wgt_below = 
     x                        (logp_dn_in - logp_up_out    )/
     x                        (logp_dn_out - logp_up_out   )*
     x                        (logp_ave_layer -
     x                         logp_full_in(jhor,jlev_in)  )/
     x                        (logp_full_in(jhor,jlev_in+1)-
     x                         logp_full_in(jhor,jlev_in)  )
                     end if
                  end if
c
                  if( jlev_in.eq.nlev_in ) then
                     wgt_middle = wgt_middle +
     x               ( logp_dn_out - logp_dn_in  )/
     x               ( logp_dn_out - logp_up_out ) 
                  end if
c
c-------------------------------------------------------------------------------
c
c  Case VI:   Input layer covers lower part of output layer and
c             part of next output layer below
c
               else if( logp_up_in.gt.logp_up_out .and.
     x                  logp_up_in.lt.logp_dn_out .and.
     x                  logp_dn_in.gt.logp_dn_out       ) then
c
                  l_infl_middle = .true.
                  logp_ave_layer =  0.5_jprb*( logp_dn_out +
     x                                     logp_up_in   )
c
                  if( logp_ave_layer.lt.
     x                    logp_full_in(jhor,jlev_in) ) then
                     if( jlev_in .eq. 1 ) then
                        wgt_middle = 
     x                        (logp_dn_out - logp_up_in  )/
     x                        (logp_dn_out - logp_up_out )
                     else
                        wgt_middle = 
     x                        (logp_dn_out - logp_up_in     )/
     x                        (logp_dn_out - logp_up_out    )*
     x                        (logp_ave_layer-
     x                         logp_full_in(jhor,jlev_in-1) )/
     x                        (logp_full_in(jhor,jlev_in) -
     x                         logp_full_in(jhor,jlev_in-1) )
                        l_infl_above = .true.
                        wgt_above = 
     x                        (logp_dn_out - logp_up_in     )/
     x                        (logp_dn_out - logp_up_out    )*
     x                        (logp_full_in(jhor,jlev_in) -
     x                         logp_ave_layer               )/
     x                        (logp_full_in(jhor,jlev_in) -
     x                         logp_full_in(jhor,jlev_in-1) )
                     end if
                  else
                     if( jlev_in.eq.nlev_in ) then
                        wgt_middle = 
     x                        (logp_dn_out - logp_up_in  )/
     x                        (logp_dn_out - logp_up_out )
                     else
                        wgt_middle = 
     x                        (logp_dn_out -    logp_up_in   )/
     x                        (logp_dn_out -    logp_up_out  )*
     x                        (logp_full_in(jhor,jlev_in+1) -
     x                         logp_ave_layer                )/
     x                        (logp_full_in(jhor,jlev_in+1) -
     x                         logp_full_in(jhor,jlev_in)    )
                        l_infl_below = .true.
                        wgt_below =
     x                        (logp_dn_out -    logp_up_in   )/
     x                        (logp_dn_out -    logp_up_out  )*
     x                        (logp_ave_layer -
     x                         logp_full_in(jhor,jlev_in)    )/
     x                        (logp_full_in(jhor,jlev_in+1) -
     x                         logp_full_in(jhor,jlev_in)    )
                     end if
                  end if
                  if( jlev_in .eq. 1 ) then
                     wgt_middle = wgt_middle +
     x               (logp_up_in-logp_up_out)/
     x               (logp_dn_out-logp_up_out) 
                  end if
c
c-------------------------------------------------------------------------------
c
               end if
c
               if( l_infl_middle ) then
                  l_added = .false.
                  do klev=1,mlev_out(jhor,jlev_out)
                     if( jlev_in.eq.
     x                   ilev_out(jhor,jlev_out,klev) ) then
                        weights_out(jhor,jlev_out,klev) =
     x                  weights_out(jhor,jlev_out,klev) + 
     x                  wgt_middle
                        l_added = .true.
                     end if
                  end do
                  if( .not.l_added ) then
                     mlev_out(jhor,jlev_out) = 
     x               mlev_out(jhor,jlev_out) + 1
                     klev = mlev_out(jhor,jlev_out)
                     ilev_out(jhor,jlev_out,klev) = jlev_in
                     weights_out(jhor,jlev_out,klev) = wgt_middle
                  end if
               end if
               if( l_infl_above ) then
                  l_added = .false.
                  do klev=1,mlev_out(jhor,jlev_out)
                     if( (jlev_in-1).eq.
     x                   ilev_out(jhor,jlev_out,klev) ) then
                        weights_out(jhor,jlev_out,klev) =
     x                  weights_out(jhor,jlev_out,klev) +
     x                  wgt_above
                        l_added = .true.
                     end if
                  end do
                  if( .not.l_added ) then
                     mlev_out(jhor,jlev_out) = 
     x               mlev_out(jhor,jlev_out) + 1
                     klev = mlev_out(jhor,jlev_out)
                     ilev_out(jhor,jlev_out,klev) = jlev_in - 1
                     weights_out(jhor,jlev_out,klev) = wgt_above
                  end if
               end if
               if( l_infl_below ) then
                  l_added = .false.
                  do klev=1,mlev_out(jhor,jlev_out)
                     if( (jlev_in+1).eq.
     x                   ilev_out(jhor,jlev_out,klev) ) then
                        weights_out(jhor,jlev_out,klev) =
     x                  weights_out(jhor,jlev_out,klev) +
     x                  wgt_below
                        l_added = .true.
                     end if
                  end do
                  if( .not.l_added ) then
                     mlev_out(jhor,jlev_out) = 
     x               mlev_out(jhor,jlev_out) + 1
                     klev = mlev_out(jhor,jlev_out)
                     ilev_out(jhor,jlev_out,klev) = jlev_in + 1
                     weights_out(jhor,jlev_out,klev) = wgt_below
                  end if
               end if
c
            end do
c
         end do
c
      end do
c
      return
      end
