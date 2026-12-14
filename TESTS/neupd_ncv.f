      program neupd_ncv
c
c     Check that cneupd and zneupd accept NCV = NEV + 1, and that
c     sneupd and dneupd (NCVR = NEV + 2) give the same results.
c     A = diag(1,...,10), NEV = 5, NCV = 6, NCVR = 7: the expected
c     Ritz values are 10, 9, 8, 7 and 6.
c
      implicit none
      integer          n, nev, ncv, lworkl, ncvr, lworkr
      parameter        (n = 10, nev = 5, ncv = 6,
     &                  lworkl = 3*ncv**2 + 5*ncv, ncvr = 7,
     &                  lworkr = 3*ncvr**2 + 6*ncvr)
      integer          iparam(11), ipntr(14), ido, info, i, j, pass
      logical          select(ncvr), failed
      Complex          resid(n), v(n,ncv), workd(3*n), workl(lworkl),
     &                 workev(2*ncv), d(nev), y(n)
      Real             rwork(ncv), tol, scnrm2
      Complex*16       zresid(n), zv(n,ncv), zworkd(3*n),
     &                 zworkl(lworkl), zworkev(2*ncv), zd(nev), zy(n)
      Double precision zrwork(ncv), ztol, dznrm2
      Real             sresid(n), sv(n,ncvr), sworkd(3*n),
     &                 sworkl(lworkr), sworkev(3*ncvr), sdr(nev+1),
     &                 sdi(nev+1), sy(n), snrm2
      Double precision dresid(n), dv(n,ncvr), dworkd(3*n),
     &                 dworkl(lworkr), dworkev(3*ncvr), ddr(nev+1),
     &                 ddi(nev+1), dy(n), dnrm2
      external         scnrm2, dznrm2, snrm2, dnrm2
c
      failed = .false.
      do 50 pass = 1, 4
         ido = 0
         info = 1
         tol = 0.0E+0
         ztol = 0.0D+0
         do 10 i = 1, n
            resid(i) = cmplx(real(i))
            zresid(i) = dcmplx(dble(i))
            sresid(i) = real(i)
            dresid(i) = dble(i)
   10    continue
         do 20 i = 1, 11
            iparam(i) = 0
   20    continue
         iparam(1) = 1
         iparam(3) = 100
         iparam(7) = 1
c
   30    continue
         if (pass .eq. 1) then
            call cnaupd(ido, 'I', n, 'LM', nev, tol, resid, ncv, v, n,
     &                  iparam, ipntr, workd, workl, lworkl, rwork,
     &                  info)
         else if (pass .eq. 2) then
            call znaupd(ido, 'I', n, 'LM', nev, ztol, zresid, ncv, zv,
     &                  n, iparam, ipntr, zworkd, zworkl, lworkl,
     &                  zrwork, info)
         else if (pass .eq. 3) then
            call snaupd(ido, 'I', n, 'LM', nev, tol, sresid, ncvr, sv,
     &                  n, iparam, ipntr, sworkd, sworkl, lworkr, info)
         else
            call dnaupd(ido, 'I', n, 'LM', nev, ztol, dresid, ncvr, dv,
     &                  n, iparam, ipntr, dworkd, dworkl, lworkr, info)
         end if
         if (ido .eq. -1 .or. ido .eq. 1) then
            do 40 i = 1, n
               if (pass .eq. 1) workd(ipntr(2)+i-1) =
     &            real(i)*workd(ipntr(1)+i-1)
               if (pass .eq. 2) zworkd(ipntr(2)+i-1) =
     &            dble(i)*zworkd(ipntr(1)+i-1)
               if (pass .eq. 3) sworkd(ipntr(2)+i-1) =
     &            real(i)*sworkd(ipntr(1)+i-1)
               if (pass .eq. 4) dworkd(ipntr(2)+i-1) =
     &            dble(i)*dworkd(ipntr(1)+i-1)
   40       continue
            go to 30
         end if
         if (info .ne. 0 .or. iparam(5) .ne. nev) then
            print *, ' Error with _naupd, info = ', info
            stop 1
         end if
c
         if (pass .eq. 1) then
            call cneupd(.true., 'A', select, d, v, n, (0.0E+0,0.0E+0),
     &                  workev, 'I', n, 'LM', nev, tol, resid, ncv, v,
     &                  n, iparam, ipntr, workd, workl, lworkl, rwork,
     &                  info)
         else if (pass .eq. 2) then
            call zneupd(.true., 'A', select, zd, zv, n,
     &                  (0.0D+0,0.0D+0), zworkev, 'I', n, 'LM', nev,
     &                  ztol, zresid, ncv, zv, n, iparam, ipntr,
     &                  zworkd, zworkl, lworkl, zrwork, info)
         else if (pass .eq. 3) then
            call sneupd(.true., 'A', select, sdr, sdi, sv, n, 0.0E+0,
     &                  0.0E+0, sworkev, 'I', n, 'LM', nev, tol,
     &                  sresid, ncvr, sv, n, iparam, ipntr, sworkd,
     &                  sworkl, lworkr, info)
         else
            call dneupd(.true., 'A', select, ddr, ddi, dv, n, 0.0D+0,
     &                  0.0D+0, dworkev, 'I', n, 'LM', nev, ztol,
     &                  dresid, ncvr, dv, n, iparam, ipntr, dworkd,
     &                  dworkl, lworkr, info)
         end if
         if (info .ne. 0) then
            print *, ' Error with _neupd, info = ', info
            stop 1
         end if
c
c        Check the Ritz values and the residuals |A*x - lambda*x|.
c
         do 45 j = 1, nev
            do 44 i = 1, n
               if (pass .eq. 1) y(i) = (real(i) - d(j))*v(i,j)
               if (pass .eq. 2) zy(i) = (dble(i) - zd(j))*zv(i,j)
               if (pass .eq. 3) sy(i) = (real(i) - sdr(j))*sv(i,j)
               if (pass .eq. 4) dy(i) = (dble(i) - ddr(j))*dv(i,j)
   44       continue
            if (pass .eq. 1) then
               print *, ' Single Ritz value: ', d(j)
               if (.not. (abs(d(j) - real(11-j)) .le. 1.0E-4 .and.
     &             scnrm2(n, y, 1) .le. 1.0E-4)) failed = .true.
            else if (pass .eq. 2) then
               print *, ' Double Ritz value: ', zd(j)
               if (.not. (abs(zd(j) - dble(11-j)) .le. 1.0D-10 .and.
     &             dznrm2(n, zy, 1) .le. 1.0D-10)) failed = .true.
            else if (pass .eq. 3) then
               print *, ' Single real Ritz value: ', sdr(j)
               if (.not. (abs(sdr(j) - real(11-j)) .le. 1.0E-4 .and.
     &             snrm2(n, sy, 1) .le. 1.0E-4)) failed = .true.
            else
               print *, ' Double real Ritz value: ', ddr(j)
               if (.not. (abs(ddr(j) - dble(11-j)) .le. 1.0D-10 .and.
     &             dnrm2(n, dy, 1) .le. 1.0D-10)) failed = .true.
            end if
   45    continue
   50 continue
      if (failed) then
         print *, ' Error: expected Ritz values 10, 9, 8, 7 and 6'
         stop 1
      end if
      end
