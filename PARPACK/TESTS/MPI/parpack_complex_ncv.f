      program parpack_complex_ncv
c
c     Check that pcneupd and pzneupd accept NCV = NEV + 1 and a process
c     with fewer than NCV rows. A = diag(1,...,10), NEV = 5, NCV = 6:
c     the expected Ritz values are 10, 9, 8, 7 and 6.
c
      implicit none
      include 'mpif.h'
      integer          ntotal, nev, ncv, lworkl
      parameter        (ntotal = 10, nev = 5, ncv = 6,
     &                  lworkl = 3*ncv**2 + 5*ncv)
      integer          iparam(11), ipntr(14), ido, info, ierr, i, j,
     &                 comm, myid, nprocs, n, start, pass
      logical          select(ncv), failed
      Complex          resid(ntotal), v(ntotal,ncv), workd(3*ntotal),
     &                 workl(lworkl), workev(2*ncv), d(nev), y(ntotal)
      Real             rwork(ncv), tol, r, pscnorm2
      Complex*16       zresid(ntotal), zv(ntotal,ncv), zworkd(3*ntotal),
     &                 zworkl(lworkl), zworkev(2*ncv), zd(nev),
     &                 zy(ntotal)
      Double precision zrwork(ncv), ztol, zr, pdznorm2
      external         pscnorm2, pdznorm2
c
      call MPI_INIT(ierr)
      comm = MPI_COMM_WORLD
      call MPI_COMM_RANK(comm, myid, ierr)
      call MPI_COMM_SIZE(comm, nprocs, ierr)
      if (nprocs .gt. ntotal) call MPI_ABORT(comm, 1, ierr)
      n = ntotal / nprocs
      if (myid .lt. mod(ntotal,nprocs)) n = n + 1
      start = myid*(ntotal/nprocs) + min(myid,mod(ntotal,nprocs))
      failed = .false.
      do 50 pass = 1, 2
         ido = 0
         info = 1
         tol = 0.0E+0
         ztol = 0.0D+0
         do 10 i = 1, n
            resid(i) = cmplx(real(start+i))
            zresid(i) = dcmplx(dble(start+i))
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
            call pcnaupd(comm, ido, 'I', n, 'LM', nev, tol, resid,
     &                   ncv, v, ntotal, iparam, ipntr, workd, workl,
     &                   lworkl, rwork, info)
         else
            call pznaupd(comm, ido, 'I', n, 'LM', nev, ztol, zresid,
     &                   ncv, zv, ntotal, iparam, ipntr, zworkd,
     &                   zworkl, lworkl, zrwork, info)
         end if
         if (ido .eq. -1 .or. ido .eq. 1) then
            do 40 i = 1, n
               if (pass .eq. 1) workd(ipntr(2)+i-1) =
     &            real(start+i)*workd(ipntr(1)+i-1)
               if (pass .eq. 2) zworkd(ipntr(2)+i-1) =
     &            dble(start+i)*zworkd(ipntr(1)+i-1)
   40       continue
            go to 30
         end if
         if (info .ne. 0 .or. iparam(5) .ne. nev) then
            print *, ' Error with _naupd, info = ', info
            call MPI_ABORT(comm, 2, ierr)
         end if
c
         if (pass .eq. 1) then
            call pcneupd(comm, .true., 'A', select, d, v, ntotal,
     &                   (0.0E+0,0.0E+0), workev, 'I', n, 'LM', nev,
     &                   tol, resid, ncv, v, ntotal, iparam, ipntr,
     &                   workd, workl, lworkl, rwork, info)
         else
            call pzneupd(comm, .true., 'A', select, zd, zv, ntotal,
     &                   (0.0D+0,0.0D+0), zworkev, 'I', n, 'LM', nev,
     &                   ztol, zresid, ncv, zv, ntotal, iparam, ipntr,
     &                   zworkd, zworkl, lworkl, zrwork, info)
         end if
         if (info .ne. 0) then
            print *, ' Error with _neupd, info = ', info
            call MPI_ABORT(comm, 2, ierr)
         end if
c
c        Check the Ritz values and the residuals |A*x - lambda*x|.
c
         do 45 j = 1, nev
            do 44 i = 1, n
               if (pass .eq. 1) y(i) = (real(start+i) - d(j))*v(i,j)
               if (pass .eq. 2) zy(i) = (dble(start+i) - zd(j))*zv(i,j)
   44       continue
            if (pass .eq. 1) then
               r = pscnorm2(comm, n, y, 1)
               if (myid .eq. 0) print *, ' Single Ritz value: ', d(j)
               if (.not. (abs(d(j) - real(11-j)) .le. 1.0E-4 .and.
     &                    r .le. 1.0E-4)) failed = .true.
            else
               zr = pdznorm2(comm, n, zy, 1)
               if (myid .eq. 0) print *, ' Double Ritz value: ', zd(j)
               if (.not. (abs(zd(j) - dble(11-j)) .le. 1.0D-10 .and.
     &                    zr .le. 1.0D-10)) failed = .true.
            end if
   45    continue
   50 continue
      call MPI_FINALIZE(ierr)
      if (failed) then
         print *, ' Error: expected Ritz values 10, 9, 8, 7 and 6'
         stop 1
      end if
      end
