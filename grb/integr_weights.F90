      subroutine integr_weights(nhor,nlev_in,nlev_out,                  &
     &                          logp_full_in,logp_half_in,              &
     &                          logp_full_out,logp_half_out,            &
     &                          maxlev_ilev,                            &
     &                          mlev_out,ilev_out,weights_out)
!
      use glkind, only: jpim,jprb
      implicit none
!
      integer(kind=jpim) nhor,nlev_in(nhor),nlev_out
      real(kind=jprb)   logp_full_in(maxlev_ilev  ,nhor),               &
     &                  logp_half_in(maxlev_ilev+1,nhor)
      real(kind=jprb)  logp_full_out(nhor,nlev_out),                    &
     &                 logp_half_out(nhor,nlev_out+1)
      integer(kind=jpim) maxlev_ilev
      integer(kind=jpim) mlev_out(nhor,nlev_out),                       &
     &        ilev_out(maxlev_ilev,nhor,nlev_out)
      real(kind=jprb) weights_out(maxlev_ilev,nhor,nlev_out)
!
!-------------------------------------------------------------------------------
!
      integer(kind=jpim) jhor,jlev_out,jlev_in,klev
      real(kind=jprb) logp_up_out,logp_dn_out,logp_up_in,logp_dn_in
      logical l_infl_middle,l_infl_above,l_infl_below
      real(kind=jprb) wgt_middle,wgt_above,wgt_below,logp_ave_layer
      logical l_added
!
!-------------------------------------------------------------------------------
!
      mlev_out(:,:)      = 0
      ilev_out(:,:,:)    = 0
      weights_out(:,:,:) = 0._jprb
!
      do jlev_out=1,nlev_out
!
         do jhor=1,nhor
!
            logp_up_out = logp_half_out(jhor,jlev_out)
            logp_dn_out = logp_half_out(jhor,jlev_out+1)
!
            do jlev_in=1,nlev_in(jhor)
!
               l_infl_middle = .false.
               l_infl_above  = .false.
               l_infl_below  = .false.
!
               logp_up_in = logp_half_in(jlev_in  ,jhor)
               logp_dn_in = logp_half_in(jlev_in+1,jhor)
!
!-------------------------------------------------------------------------------
!
!  Case I : Extrapolation downwards
!
               if( jlev_in.eq.nlev_in(jhor) .and.                       &
     &             logp_up_out.ge.logp_dn_in      ) then
!
                  l_infl_middle = .true.
                  wgt_middle         = 1._jprb
!
!-------------------------------------------------------------------------------
!
!  Case II: Extrapolation upwards
!
               else if( jlev_in .eq. 1 .and.                            &
     &                  logp_dn_out.le.logp_up_in ) then
!
                  l_infl_middle = .true.
                  wgt_middle         = 1._jprb
!
!-------------------------------------------------------------------------------
!
!  Case III:  Input layer completely inside output layer
!
               else if( logp_up_in.ge.logp_up_out .and.                 &
     &                  logp_dn_in.le.logp_dn_out      ) then
!
                  l_infl_middle = .true.
                  wgt_middle =                                          &
     &                  ( logp_dn_in  - logp_up_in  )/                  &
     &                  ( logp_dn_out - logp_up_out )
                  if( jlev_in .eq. 1 ) then
                     wgt_middle = wgt_middle +                          &
     &                  ( logp_up_in  - logp_up_out )/                  &
     &                  ( logp_dn_out - logp_up_out )
                  else if( jlev_in.eq.nlev_in(jhor) ) then
                     wgt_middle = wgt_middle +                          &
     &                  ( logp_dn_out - logp_dn_in  )/                  &
     &                  ( logp_dn_out - logp_up_out )
                  end if
!
!-------------------------------------------------------------------------------
!
!  Case IV:   Output layer completely inside input layer
!
               else if( logp_up_in.le.logp_up_out .and.                 &
     &                  logp_dn_in.ge.logp_dn_out      ) then
!
                  l_infl_middle = .true.
                  if( logp_full_out(jhor,jlev_out).lt.                  &
     &                logp_full_in(jhor,jlev_in)       ) then
                     if( jlev_in .eq. 1 ) then
                        wgt_middle = 1._jprb
                     else
                        wgt_middle =                                    &
     &                        ( logp_full_out(jhor,jlev_out) -          &
     &                          logp_full_in(jlev_in-1,jhor)  )/        &
     &                        ( logp_full_in(jlev_in  ,jhor) -            &
     &                          logp_full_in(jlev_in-1,jhor)  )
                        l_infl_above = .true.
                        wgt_above =                                     &
     &                        ( logp_full_in(jlev_in,jhor) -            &
     &                          logp_full_out(jhor,jlev_out)  )/        &
     &                        ( logp_full_in(jlev_in  ,jhor) -            &
     &                          logp_full_in(jlev_in-1,jhor)  )
                     end if
                  else
                     if( jlev_in.eq.nlev_in(jhor) ) then
                        wgt_middle = 1._jprb
                     else
                        wgt_middle =                                    &
     &                        ( logp_full_in(jlev_in+1,jhor) -          &
     &                          logp_full_out(jhor,jlev_out) )/         &
     &                        ( logp_full_in(jlev_in+1,jhor) -          &
     &                          logp_full_in(jlev_in  ,jhor)   )
                        l_infl_below = .true.
                        wgt_below =                                     &
     &                        ( logp_full_out(jhor,jlev_out) -          &
     &                          logp_full_in(jlev_in  ,jhor)   )/         &
     &                        ( logp_full_in(jlev_in+1,jhor) -          &
     &                          logp_full_in(jlev_in  ,jhor)   )
                     end if
                  end if
!
!-------------------------------------------------------------------------------
!
!  Case V:    Input layer covers upper part of output layer and
!             lower part of next output layer above. Possibly also
!             the input layer below covers the rest of the
!             output layer.
!
               else if( logp_up_in.le.logp_up_out .and.                 &
     &                  logp_dn_in.gt.logp_up_out .and.                 &
     &                  logp_dn_in.le.logp_dn_out ) then
!
                  l_infl_middle = .true.
                  logp_ave_layer =  0.5_jprb*( logp_up_out +            &
     &                                    logp_dn_in    )
!
                  if( logp_ave_layer.lt.                                &
     &                     logp_full_in(jlev_in,jhor) ) then
                     if( jlev_in .eq. 1 ) then
                        wgt_middle =                                    &
     &                        (logp_dn_in - logp_up_out  )/             &
     &                        (logp_dn_out - logp_up_out )
                     else
                        wgt_middle =                                    &
     &                        (logp_dn_in - logp_up_out     )/          &
     &                        (logp_dn_out - logp_up_out    )*          &
     &                        (logp_ave_layer -                         &
     &                         logp_full_in(jlev_in-1,jhor) )/          &
     &                        (logp_full_in(jlev_in  ,jhor) -             &
     &                         logp_full_in(jlev_in-1,jhor) )
                        l_infl_above = .true.
                        wgt_above =                                     &
     &                        (logp_dn_in - logp_up_out     )/          &
     &                        (logp_dn_out - logp_up_out    )*          &
     &                        (logp_full_in(jlev_in,jhor) -             &
     &                         logp_ave_layer               )/          &
     &                        (logp_full_in(jlev_in  ,jhor) -             &
     &                         logp_full_in(jlev_in-1,jhor) )
                     end if
                  else
                     if( jlev_in.eq.nlev_in(jhor) ) then
                        wgt_middle =                                    &
     &                        (logp_dn_in - logp_up_out    )/           &
     &                        (logp_dn_out  - logp_up_out  )
                     else
                        wgt_middle =                                    &
     &                        (logp_dn_in - logp_up_out    )/           &
     &                        (logp_dn_out - logp_up_out   )*           &
     &                        (logp_full_in(jlev_in+1,jhor)-            &
     &                         logp_ave_layer              )/           &
     &                        (logp_full_in(jlev_in+1,jhor)-            &
     &                         logp_full_in(jlev_in  ,jhor)  )
                        l_infl_below = .true.
                        wgt_below =                                     &
     &                        (logp_dn_in - logp_up_out    )/           &
     &                        (logp_dn_out - logp_up_out   )*           &
     &                        (logp_ave_layer -                         &
     &                         logp_full_in(jlev_in  ,jhor)  )/           &
     &                        (logp_full_in(jlev_in+1,jhor)-            &
     &                         logp_full_in(jlev_in  ,jhor)  )
                     end if
                  end if
!
                  if( jlev_in.eq.nlev_in(jhor) ) then
                     wgt_middle = wgt_middle +                          &
     &               ( logp_dn_out - logp_dn_in  )/                     &
     &               ( logp_dn_out - logp_up_out )
                  end if
!
!-------------------------------------------------------------------------------
!
!  Case VI:   Input layer covers lower part of output layer and
!             part of next output layer below
!
               else if( logp_up_in.gt.logp_up_out .and.                 &
     &                  logp_up_in.lt.logp_dn_out .and.                 &
     &                  logp_dn_in.gt.logp_dn_out       ) then
!
                  l_infl_middle = .true.
                  logp_ave_layer =  0.5_jprb*( logp_dn_out +            &
     &                                     logp_up_in   )
!
                  if( logp_ave_layer.lt.                                &
     &                    logp_full_in(jhor,jlev_in) ) then
                     if( jlev_in .eq. 1 ) then
                        wgt_middle =                                    &
     &                        (logp_dn_out - logp_up_in  )/             &
     &                        (logp_dn_out - logp_up_out )
                     else
                        wgt_middle =                                    &
     &                        (logp_dn_out - logp_up_in     )/          &
     &                        (logp_dn_out - logp_up_out    )*          &
     &                        (logp_ave_layer-                          &
     &                         logp_full_in(jlev_in-1,jhor) )/          &
     &                        (logp_full_in(jlev_in  ,jhor) -           &
     &                         logp_full_in(jlev_in-1,jhor) )
                        l_infl_above = .true.
                        wgt_above =                                     &
     &                        (logp_dn_out - logp_up_in     )/          &
     &                        (logp_dn_out - logp_up_out    )*          &
     &                        (logp_full_in(jlev_in,jhor) -             &
     &                         logp_ave_layer               )/          &
     &                        (logp_full_in(jlev_in  ,jhor) -           &
     &                         logp_full_in(jlev_in-1,jhor) )
                     end if
                  else
                     if( jlev_in.eq.nlev_in(jhor) ) then
                        wgt_middle =                                    &
     &                        (logp_dn_out - logp_up_in  )/             &
     &                        (logp_dn_out - logp_up_out )
                     else
                        wgt_middle =                                    &
     &                        (logp_dn_out -    logp_up_in   )/         &
     &                        (logp_dn_out -    logp_up_out  )*         &
     &                        (logp_full_in(jlev_in+1,jhor) -           &
     &                         logp_ave_layer                )/         &
     &                        (logp_full_in(jlev_in+1,jhor) -           &
     &                         logp_full_in(jlev_in  ,jhor)    )
                        l_infl_below = .true.
                        wgt_below =                                     &
     &                        (logp_dn_out -    logp_up_in   )/         &
     &                        (logp_dn_out -    logp_up_out  )*         &
     &                        (logp_ave_layer -                         &
     &                         logp_full_in(jlev_in  ,jhor)    )/       &
     &                        (logp_full_in(jlev_in+1,jhor) -           &
     &                         logp_full_in(jlev_in  ,jhor)    )
                     end if
                  end if
                  if( jlev_in .eq. 1 ) then
                     wgt_middle = wgt_middle +                          &
     &               (logp_up_in-logp_up_out)/                          &
     &               (logp_dn_out-logp_up_out)
                  end if
!
!-------------------------------------------------------------------------------
!
               end if
!
               if( l_infl_middle ) then
                  l_added = .false.
                  do klev=1,mlev_out(jhor,jlev_out)
                     if( jlev_in.eq.                                    &
     &                   ilev_out(jhor,jlev_out,klev) ) then
                        weights_out(klev,jhor,jlev_out) =               &
     &                  weights_out(klev,jhor,jlev_out) +               &
     &                  wgt_middle
                        l_added = .true.
                     end if
                  end do
                  if( .not.l_added ) then
                     mlev_out(jhor,jlev_out) =                          &
     &               mlev_out(jhor,jlev_out) + 1
                     klev = mlev_out(jhor,jlev_out)
                     ilev_out(klev,jhor,jlev_out) = jlev_in
                     weights_out(klev,jhor,jlev_out) = wgt_middle
                  end if
               end if
               if( l_infl_above ) then
                  l_added = .false.
                  do klev=1,mlev_out(jhor,jlev_out)
                     if( (jlev_in-1).eq.                                &
     &                   ilev_out(jhor,jlev_out,klev) ) then
                        weights_out(klev,jhor,jlev_out) =               &
     &                  weights_out(klev,jhor,jlev_out) +               &
     &                  wgt_above
                        l_added = .true.
                     end if
                  end do
                  if( .not.l_added ) then
                     mlev_out(jhor,jlev_out) =                          &
     &               mlev_out(jhor,jlev_out) + 1
                     klev = mlev_out(jhor,jlev_out)
                     ilev_out(klev,jhor,jlev_out) = jlev_in - 1
                     weights_out(klev,jhor,jlev_out) = wgt_above
                  end if
               end if
               if( l_infl_below ) then
                  l_added = .false.
                  do klev=1,mlev_out(jhor,jlev_out)
                     if( (jlev_in+1).eq.                                &
     &                   ilev_out(klev,jhor,jlev_out) ) then
                        weights_out(klev,jhor,jlev_out) =               &
     &                  weights_out(klev,jhor,jlev_out) +               &
     &                  wgt_below
                        l_added = .true.
                     end if
                  end do
                  if( .not.l_added ) then
                     mlev_out(jhor,jlev_out) =                          &
     &               mlev_out(jhor,jlev_out) + 1
                     klev = mlev_out(jhor,jlev_out)
                     ilev_out(klev,jhor,jlev_out) = jlev_in + 1
                     weights_out(klev,jhor,jlev_out) = wgt_below
                  end if
               end if
!
            end do
!
         end do
!
      end do
!
      return
      end
