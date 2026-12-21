!=====================================================================
! PROGRAM  : CEK_NUTRIEN_ALGA
! TUGAS    : Proyek Akhir Pemrograman Dasar Oseanografi Komputasi
! JUDUL    : Cek Kadar Nutrien Air Laut untuk Cegah Ledakan Alga
! KELOMPOK : Kelompok 4, 1. Nail Budi Nur'afif (12925019) 
!                        2. Trea Kamil (12925034)
!						 3. Raden Fariel Dafasya Wikansah (12925044) 
PROGRAM cek_nutrien_alga
  IMPLICIT NONE

  ! ---------- konstanta (angka batas bisa diubah di sini) ----------
  INTEGER, PARAMETER :: maks = 2000       ! jumlah titik maksimum
  REAL, PARAMETER :: ar_n      = 14.007   ! massa atom nitrogen
  REAL, PARAMETER :: ar_p      = 30.974   ! massa atom fosfor
  REAL, PARAMETER :: bm_nitrat = 0.008    ! baku mutu nitrat (mg/L)
  REAL, PARAMETER :: bm_fosfat = 0.015    ! baku mutu fosfat (mg/L)
  REAL, PARAMETER :: faktor    = 5.0      ! batas kritis = 5 x baku mutu
  REAL, PARAMETER :: klo_waspada = 2.5    ! klorofil waspada (ug/L)
  REAL, PARAMETER :: klo_risiko  = 8.0    ! klorofil risiko (ug/L)
  REAL, PARAMETER :: dep_maks    = 10.0   ! lapisan permukaan yang dipakai (m)
  INTEGER, PARAMETER :: maks_buf = 299900 ! ukuran terbesar satu stasiun (karakter)

  ! ---------- data tiap titik (array 1D) ----------
  CHARACTER(LEN=11) :: kode(maks)
  INTEGER :: tahun(maks), bulan(maks), tanggal(maks)
  REAL    :: lintang(maks), bujur(maks)
  REAL    :: nitrat(maks), fosfat(maks), klorofil(maks)
  REAL    :: rn(maks), rp(maks)            ! rasio nitrat dan fosfat
  INTEGER :: stat_titik(maks)              ! 0=tidak ada data 1=aman 2=waspada 3=risiko
  CHARACTER(LEN=8) :: pemicu(maks)         ! penyebab status

  ! ---------- variabel bantu ----------
  CHARACTER(LEN=20)  :: nama_file
  CHARACTER(LEN=8)   :: nama_berkas(2)
  CHARACTER(LEN=80)  :: baris
  CHARACTER(LEN=300000) :: buf               ! satu stasiun WOD (gabungan baris)
  CHARACTER(LEN=120) :: sumber
  CHARACTER(LEN=11)  :: kd
  CHARACTER(LEN=14)  :: teks
  CHARACTER(LEN=7)   :: t_nit, t_fos, t_rn, t_rp, t_klo
  CHARACTER(LEN=20)  :: batang
  CHARACTER(LEN=2)   :: arah_lat, arah_bj
  INTEGER :: i, j, k, m, b, n, ios, u, th, bl, tg
  INTEGER :: jumlah(0:3), target, panjang_file, panjang_sumber
  INTEGER :: st_nut, st_klo, n_nut, n_klo, n_ada, imaks_n, imaks_p, imaks_k
  INTEGER :: unit_cetak(2)
  INTEGER :: ib, ip, nbyte, posisi, n_cast, n_besar
  LOGICAL :: tampil
  REAL    :: lat, lon, dep, nit, fos, klo
  REAL    :: rmaks, mg, persen
  REAL    :: sum_n, sum_p, sum_k, lat_abs, bj_abs

  !-------------------------------------------------------------
  ! 1 dan 2. BACA FILE WOD (OSDO3012 dan CTDO3012)
  !    Satu stasiun = beberapa baris 80 karakter. Baris pertama memuat
  !    jumlah karakter stasiun, jadi baris-baris itu digabung dulu ke
  !    buf, lalu diuraikan oleh subrutin proses_cast (di akhir program).
  !-------------------------------------------------------------
  nama_berkas(1) = 'OSDO3012'
  nama_berkas(2) = 'CTDO3012'
  nama_file = 'OSDO3012 + CTDO3012'
  panjang_file = LEN_TRIM(nama_file)
  sumber = 'World Ocean Database (WOD18), lapisan 0-10 m, hanya data lolos kontrol mutu'
  panjang_sumber = LEN_TRIM(sumber)

  n = 0
  n_cast = 0
  n_besar = 0

  DO ib = 1, 2
     OPEN(UNIT=10, FILE=nama_berkas(ib), STATUS='OLD', IOSTAT=ios)
     IF (ios /= 0) THEN
        WRITE(*,*) 'PERINGATAN: file ', nama_berkas(ib), ' tidak ditemukan, dilewati.'
        WRITE(*,*) 'Taruh file itu di folder yang sama dengan program.'
     ELSE
        ios = 0
        DO WHILE (ios == 0)
           READ(10,'(A80)',IOSTAT=ios) baris
           IF (ios == 0) THEN
              IF (baris(1:1) == 'C' .OR. baris(1:1) == 'B' .OR. baris(1:1) == 'A') THEN
                 n_cast = n_cast + 1
                 buf(1:80) = baris
                 ip = 2
                 CALL ambil_bulat(nbyte)          ! jumlah karakter stasiun ini
                 posisi = 80
                 IF (nbyte > maks_buf) THEN
                    n_besar = n_besar + 1         ! terlalu besar: dilewati saja
                    DO WHILE (posisi < nbyte)
                       READ(10,'(A80)',IOSTAT=ios) baris
                       IF (ios /= 0) EXIT
                       posisi = posisi + 80
                    END DO
                 ELSE
                    DO WHILE (posisi < nbyte)
                       READ(10,'(A80)',IOSTAT=ios) baris
                       IF (ios /= 0) EXIT
                       buf(posisi+1:posisi+80) = baris
                       posisi = posisi + 80
                    END DO
                    IF (ios == 0) CALL proses_cast
                 END IF
              END IF
           END IF
        END DO
        CLOSE(10)
     END IF
  END DO

  IF (n == 0) THEN
     WRITE(*,*) 'ERROR: tidak ada data yang terbaca.'
     WRITE(*,*) 'Tekan Enter untuk keluar...'
     READ(*,'(A)',IOSTAT=ios) kd
     STOP
  END IF
  IF (n >= maks) WRITE(*,*) 'PERINGATAN: titik melebihi maks, sisanya tidak dibaca.'

  !-------------------------------------------------------------
  ! 3. HITUNG RASIO DAN TENTUKAN STATUS TIAP TITIK
  !    rasio = kadar terukur / baku mutu  (rasio > 1 = melewati baku mutu)
  !-------------------------------------------------------------
  DO i = 0, 3
     jumlah(i) = 0
  END DO

  DO i = 1, n
     st_nut    = 0
     st_klo    = 0
     rn(i)     = 0.0
     rp(i)     = 0.0
     pemicu(i) = '-'

     ! --- status dari nutrien (kalau datanya ada)
     IF (nitrat(i) >= 0.0 .AND. fosfat(i) >= 0.0) THEN
        mg = nitrat(i) * ar_n / 1000.0          ! uM -> mg/L
        rn(i) = mg / bm_nitrat
        mg = fosfat(i) * ar_p / 1000.0
        rp(i) = mg / bm_fosfat
        rmaks = MAX(rn(i), rp(i))

        IF (rmaks <= 1.0) THEN
           st_nut = 1
        ELSE IF (rmaks <= faktor) THEN
           st_nut = 2
        ELSE
           st_nut = 3
        END IF

        IF (rn(i) > 1.0 .AND. rp(i) > 1.0) THEN
           pemicu(i) = 'N + P'
        ELSE IF (rn(i) > 1.0) THEN
           pemicu(i) = 'Nitrat'
        ELSE IF (rp(i) > 1.0) THEN
           pemicu(i) = 'Fosfat'
        END IF
     END IF

     ! --- status dari klorofil (kalau datanya ada)
     IF (klorofil(i) >= 0.0) THEN
        IF (klorofil(i) <= klo_waspada) THEN
           st_klo = 1
        ELSE IF (klorofil(i) <= klo_risiko) THEN
           st_klo = 2
        ELSE
           st_klo = 3
        END IF
     END IF

     ! --- status akhir = yang paling buruk
     stat_titik(i) = MAX(st_nut, st_klo)
     IF (st_klo > st_nut .AND. st_klo >= 2) pemicu(i) = 'Klorofil'

     jumlah(stat_titik(i)) = jumlah(stat_titik(i)) + 1
  END DO

  !-------------------------------------------------------------
  ! 4. RATA-RATA DAN NILAI TERTINGGI
  !-------------------------------------------------------------
  n_ada = n - jumlah(0)
  n_nut = 0
  n_klo = 0
  sum_n = 0.0
  sum_p = 0.0
  sum_k = 0.0
  imaks_n = 0
  imaks_p = 0
  imaks_k = 0

  DO i = 1, n
     IF (nitrat(i) >= 0.0 .AND. fosfat(i) >= 0.0) THEN
        n_nut = n_nut + 1
        sum_n = sum_n + nitrat(i)
        sum_p = sum_p + fosfat(i)
        IF (imaks_n == 0) imaks_n = i
        IF (imaks_p == 0) imaks_p = i
        IF (nitrat(i) > nitrat(imaks_n)) imaks_n = i
        IF (fosfat(i) > fosfat(imaks_p)) imaks_p = i
     END IF
     IF (klorofil(i) >= 0.0) THEN
        n_klo = n_klo + 1
        sum_k = sum_k + klorofil(i)
        IF (imaks_k == 0) imaks_k = i
        IF (klorofil(i) > klorofil(imaks_k)) imaks_k = i
     END IF
  END DO

  !-------------------------------------------------------------
  ! 5. CETAK LAPORAN
  !    Laporan ditulis ke layar (unit 6) dan ke file (unit 20)
  !    dengan perintah yang sama, jadi cukup ditulis satu kali.
  !-------------------------------------------------------------
  OPEN(UNIT=20, FILE='laporan_nutrien.txt')
  unit_cetak(1) = 6
  unit_cetak(2) = 20

  DO k = 1, 2
     u = unit_cetak(k)

     ! ----- judul dan batas penilaian
     WRITE(u,100)
     WRITE(u,101)
     WRITE(u,100)
     WRITE(u,102) nama_file(1:panjang_file)
     WRITE(u,103) sumber(1:panjang_sumber)
     WRITE(u,104) n
     WRITE(u,111) n_cast
     WRITE(u,105)
     WRITE(u,106) bm_nitrat, bm_nitrat*1000.0/ar_n, faktor*bm_nitrat*1000.0/ar_n
     WRITE(u,107) bm_fosfat, bm_fosfat*1000.0/ar_p, faktor*bm_fosfat*1000.0/ar_p
     WRITE(u,108) klo_waspada, klo_risiko
     WRITE(u,109) faktor
     WRITE(u,110) faktor

     ! ----- tiga bagian tabel: (1) semua titik (2) risiko tinggi (3) waspada
     DO b = 1, 3

        IF (b == 1) THEN
           WRITE(u,120)
        END IF

        IF (b == 2) THEN
           ! ringkasan jumlah ditaruh sebelum daftar risiko
           WRITE(u,130)
           DO i = 1, 3
              IF (i == 1) teks = 'AMAN'
              IF (i == 2) teks = 'WASPADA'
              IF (i == 3) teks = 'RISIKO TINGGI'
              persen = 100.0 * REAL(jumlah(i)) / REAL(n_ada)
              j = NINT(persen / 5.0)              ! 1 tanda # = 5 persen
              batang = ' '
              DO m = 1, j
                 batang(m:m) = '#'
              END DO
              WRITE(u,131) teks, jumlah(i), persen, batang
           END DO
           WRITE(u,132) jumlah(2) + jumlah(3)
           WRITE(u,133) jumlah(3)
           WRITE(u,134) jumlah(3)
        END IF

        IF (b == 3) THEN
           WRITE(u,135) jumlah(2)
        END IF

        ! status yang ditampilkan pada bagian ini
        target = 0
        IF (b == 2) target = 3
        IF (b == 3) target = 2

        IF (b > 1 .AND. jumlah(target) == 0) THEN
           WRITE(u,*) '   (tidak ada titik pada kategori ini)'
        ELSE
           WRITE(u,140)
           WRITE(u,141)
           DO i = 1, n
              tampil = .FALSE.
              IF (b == 1) tampil = .TRUE.
              IF (b > 1 .AND. stat_titik(i) == target) tampil = .TRUE.

              IF (tampil) THEN
                 ! teks status
                 IF (stat_titik(i) == 1) THEN
                    teks = 'AMAN'
                 ELSE IF (stat_titik(i) == 2) THEN
                    teks = 'WASPADA'
                 ELSE IF (stat_titik(i) == 3) THEN
                    teks = 'RISIKO TINGGI'
                 ELSE
                    teks = 'TIDAK ADA DATA'
                 END IF

                 ! posisi: nilai mutlak + arah (LU/LS, BT/BB)
                 lat_abs = ABS(lintang(i))
                 bj_abs  = ABS(bujur(i))
                 arah_lat = 'LU'
                 IF (lintang(i) < 0.0) arah_lat = 'LS'
                 arah_bj = 'BT'
                 IF (bujur(i) < 0.0) arah_bj = 'BB'

                 ! kolom angka; tanda - kalau datanya tidak ada
                 t_nit = '      -'
                 t_fos = '      -'
                 t_rn  = '      -'
                 t_rp  = '      -'
                 t_klo = '      -'
                 IF (nitrat(i) >= 0.0 .AND. fosfat(i) >= 0.0) THEN
                    WRITE(t_nit,'(F7.2)') nitrat(i)
                    WRITE(t_fos,'(F7.2)') fosfat(i)
                    WRITE(t_rn,'(F7.2)') rn(i)
                    WRITE(t_rp,'(F7.2)') rp(i)
                 END IF
                 IF (klorofil(i) >= 0.0) WRITE(t_klo,'(F7.3)') klorofil(i)

                 WRITE(u,142) i, kode(i), tahun(i), bulan(i), tanggal(i), &
                              lat_abs, arah_lat, bj_abs, arah_bj, &
                              t_nit, t_fos, t_rn, t_rp, t_klo, teks, pemicu(i)
              END IF
           END DO
           WRITE(u,141)
        END IF

        IF (b == 1) THEN
           WRITE(u,143)
        END IF
     END DO

     ! ----- lokasi titik risiko tinggi
     IF (jumlah(3) > 0) THEN
        WRITE(u,150)
        DO i = 1, n
           IF (stat_titik(i) == 3) THEN
              lat_abs = ABS(lintang(i))
              bj_abs  = ABS(bujur(i))
              arah_lat = 'LU'
              IF (lintang(i) < 0.0) arah_lat = 'LS'
              arah_bj = 'BT'
              IF (bujur(i) < 0.0) arah_bj = 'BB'
              WRITE(u,151) i, kode(i), lat_abs, arah_lat, bj_abs, arah_bj, &
                           tahun(i), bulan(i), tanggal(i), pemicu(i)
           END IF
        END DO
     END IF

     ! ----- nilai rata-rata dan tertinggi
     WRITE(u,160)
     IF (n_nut > 0) THEN
        WRITE(u,161) n_nut, sum_n/REAL(n_nut), sum_p/REAL(n_nut)
        kd = kode(imaks_n)
        lat_abs = ABS(lintang(imaks_n))
        bj_abs  = ABS(bujur(imaks_n))
        WRITE(u,162) kd, nitrat(imaks_n), rn(imaks_n), lat_abs, bj_abs
        kd = kode(imaks_p)
        lat_abs = ABS(lintang(imaks_p))
        bj_abs  = ABS(bujur(imaks_p))
        WRITE(u,163) kd, fosfat(imaks_p), rp(imaks_p), lat_abs, bj_abs
     END IF
     IF (n_klo > 0) THEN
        WRITE(u,164) n_klo, sum_k/REAL(n_klo)
        kd = kode(imaks_k)
        lat_abs = ABS(lintang(imaks_k))
        bj_abs  = ABS(bujur(imaks_k))
        WRITE(u,165) kd, klorofil(imaks_k), lat_abs, bj_abs
     END IF

     ! ----- kesimpulan
     WRITE(u,170)
     IF (jumlah(3) > 0) THEN
        WRITE(u,*) '   PERINGATAN: ada titik berstatus RISIKO TINGGI lonjakan alga.'
        WRITE(u,*) '   Tindakan: cek sumber nutrien (sungai, limbah, sisa pakan),'
        WRITE(u,*) '   ukur klorofil-a, dan pantau setiap hari.'
     ELSE IF (jumlah(2) > 0) THEN
        WRITE(u,*) '   PERHATIAN: ada titik berstatus WASPADA (di atas batas aman).'
        WRITE(u,*) '   Tindakan: perketat pemantauan dan telusuri sumber nutrien.'
     ELSE
        WRITE(u,*) '   Semua titik AMAN. Lanjutkan pemantauan rutin.'
     END IF
     WRITE(u,100)
  END DO
  CLOSE(20)

  WRITE(*,*) ' '
  WRITE(*,*) ' Laporan juga disimpan di file laporan_nutrien.txt'
  WRITE(*,*) ' Tekan Enter untuk keluar...'
  READ(*,'(A)',IOSTAT=ios) kd

  !-------------------------------------------------------------
  ! FORMAT OUTPUT
  !-------------------------------------------------------------
100 FORMAT(' ',78('='))
101 FORMAT('   CEK KADAR NUTRIEN AIR LAUT UNTUK CEGAH LEDAKAN ALGA (ALGAL BLOOM)')
102 FORMAT('   File data    : ',A)
103 FORMAT('   Sumber data  : ',A)
104 FORMAT('   Jumlah titik : ',I5,'  (stasiun yang punya data nutrien atau klorofil)')
111 FORMAT('   Stasiun WOD  : ',I5,'  (semua stasiun di kedua file)')
105 FORMAT(/,'   BATAS PENILAIAN',/,'   Parameter        Baku mutu(mg/L)  Baku mutu(uM)  Batas kritis(uM)')
106 FORMAT('   Nitrat (NO3-N)   ',F9.3,8X,F8.3,8X,F8.3)
107 FORMAT('   Fosfat (PO4-P)   ',F9.3,8X,F8.3,8X,F8.3)
108 FORMAT('   Klorofil-a       WASPADA > ',F3.1,' ug/L ; RISIKO TINGGI > ',F3.1,' ug/L')
109 FORMAT('   Aturan: WASPADA = ada yang melewati batas, nutrien masih <= ',F3.1,' x baku mutu')
110 FORMAT('           RISIKO TINGGI = nutrien > ',F3.1,' x baku mutu atau klorofil > 8 ug/L')

120 FORMAT(/,'   HASIL SEMUA TITIK   (R = kadar / baku mutu ; R > 1 berarti melewati baku mutu)')
130 FORMAT(/,'   RINGKASAN HASIL')
131 FORMAT('   ',A14,' : ',I3,' titik (',F5.1,' %)  ',A)
132 FORMAT('   Titik perlu perhatian (WASPADA + RISIKO TINGGI) : ',I5)
133 FORMAT('   Titik berisiko tinggi lonjakan alga             : ',I5)
134 FORMAT(/,'   DAFTAR TITIK RISIKO TINGGI LONJAKAN ALGA  -> ',I3,' titik')
135 FORMAT(/,'   DAFTAR TITIK WASPADA (di atas batas aman, belum kritis)  -> ',I3,' titik')

140 FORMAT('  No Kode        Tanggal    Lintang   Bujur      NO3(uM) PO4(uM)   R-NO3   R-PO4  Klo(ug/L) Status         Pemicu')
141 FORMAT(' ',114('-'))
142 FORMAT(1X,I3,1X,A11,1X,I4,'-',I2.2,'-',I2.2,1X,F6.2,1X,A2,1X,F7.2,1X,A2,2X,A7,1X,A7,1X,A7,1X,A7,1X,A7,2X,A14,1X,A8)
143 FORMAT('   Catatan: - = data tidak ada. LU/LS = Lintang Utara/Selatan, BT/BB = Bujur Timur/Barat.')

150 FORMAT(/,'   LOKASI TITIK RISIKO TINGGI:')
151 FORMAT('   >> Titik no. ',I3,' (',A11,') di ',F6.2,' ',A2,', ',F7.2,' ',A2,' tgl ',I4,'-',I2.2,'-',I2.2,' penyebab: ',A8)

160 FORMAT(/,'   NILAI RATA-RATA DAN TERTINGGI')
161 FORMAT('   Nutrien (',I4,' titik): rata-rata nitrat = ',F7.3,' uM | fosfat = ',F7.3,' uM')
162 FORMAT('   Nitrat tertinggi   : ',A11,F8.3,' uM (R=',F6.2,') di lintang ',F6.2,', bujur ',F7.2)
163 FORMAT('   Fosfat tertinggi   : ',A11,F8.3,' uM (R=',F6.2,') di lintang ',F6.2,', bujur ',F7.2)
164 FORMAT('   Klorofil (',I4,' titik): rata-rata = ',F7.3,' ug/L')
165 FORMAT('   Klorofil tertinggi : ',A11,F8.3,' ug/L di lintang ',F6.2,', bujur ',F7.2)
170 FORMAT(/,'   KESIMPULAN')

  !=============================================================
  ! SUBRUTIN PEMBACA FORMAT WOD (memakai buf dan ip dari program utama)
  !=============================================================
CONTAINS

  SUBROUTINE ubah(pos, jml, hasil)
    ! jml karakter mulai buf(pos:pos) -> bilangan bulat
    ! spasi diabaikan, tanda '-' berarti negatif
    INTEGER, INTENT(IN)  :: pos, jml
    INTEGER, INTENT(OUT) :: hasil
    INTEGER :: q
    LOGICAL :: negatif
    hasil = 0
    negatif = .FALSE.
    DO q = pos, pos + jml - 1
       IF (buf(q:q) == '-') THEN
          negatif = .TRUE.
       ELSE IF (buf(q:q) >= '0' .AND. buf(q:q) <= '9') THEN
          hasil = hasil * 10 + (ICHAR(buf(q:q)) - ICHAR('0'))
       END IF
    END DO
    IF (negatif) hasil = -hasil
  END SUBROUTINE ubah

  SUBROUTINE ambil_bulat(nilai)
    ! bilangan bulat WOD: 1 digit lebar, lalu nilainya ('-' = kosong)
    INTEGER, INTENT(OUT) :: nilai
    INTEGER :: w
    IF (buf(ip:ip) == '-') THEN
       nilai = -9999
       ip = ip + 1
    ELSE
       CALL ubah(ip, 1, w)
       ip = ip + 1
       CALL ubah(ip, w, nilai)
       ip = ip + w
    END IF
  END SUBROUTINE ambil_bulat

  SUBROUTINE ambil_real(nilai, ada)
    ! bilangan real WOD: S T P nilai ('-' di posisi S = kosong)
    ! S = angka signifikan, T = jumlah digit, P = angka di belakang koma
    REAL,    INTENT(OUT) :: nilai
    LOGICAL, INTENT(OUT) :: ada
    INTEGER :: tt, pp, iv
    IF (buf(ip:ip) == '-') THEN
       nilai = -9.0
       ada = .FALSE.
       ip = ip + 1
    ELSE
       CALL ubah(ip+1, 1, tt)
       CALL ubah(ip+2, 1, pp)
       ip = ip + 3
       CALL ubah(ip, tt, iv)
       ip = ip + tt
       nilai = REAL(iv) / 10.0**pp
       ada = .TRUE.
    END IF
  END SUBROUTINE ambil_real

  SUBROUTINE proses_cast
    ! uraikan satu stasiun di buf; simpan ke array bila datanya terpakai
    INTEGER :: idcast, cruise, nlev, nvar, nmeta, kv, mm, lv, vv, hh, w, tot
    INTEGER :: thn, bln, tgl, dummy
    INTEGER :: kol_nit, kol_fos, kol_klo
    LOGICAL :: ada, ada_v, ada_lat, ada_lon, ok_nut, ok_klo
    CHARACTER(LEN=2) :: negara
    CHARACTER(LEN=9) :: nomor
    CHARACTER(LEN=1) :: fl
    REAL :: waktu, lat0, lon0, dep0, v, dummy_r
    REAL :: d_nit, d_fos, d_klo, v_nit, v_fos, v_klo

    ! ----- header utama
    ip = 2
    CALL ambil_bulat(nbyte)
    CALL ambil_bulat(idcast)
    negara = buf(ip:ip+1)
    ip = ip + 2
    CALL ambil_bulat(cruise)
    CALL ubah(ip, 4, thn)
    ip = ip + 4
    CALL ubah(ip, 2, bln)
    ip = ip + 2
    CALL ubah(ip, 2, tgl)
    ip = ip + 2
    CALL ambil_real(waktu, ada)
    CALL ambil_real(lat0, ada_lat)
    CALL ambil_real(lon0, ada_lon)
    CALL ambil_bulat(nlev)
    ip = ip + 1                          ! jenis profil (0 = level pengamatan)
    CALL ubah(ip, 2, nvar)
    ip = ip + 2

    ! ----- daftar variabel (cari kolom fosfat, nitrat, klorofil)
    kol_nit = 0
    kol_fos = 0
    kol_klo = 0
    DO vv = 1, nvar
       CALL ambil_bulat(kv)
       ip = ip + 1                       ! flag mutu variabel
       CALL ambil_bulat(nmeta)
       DO mm = 1, nmeta
          CALL ambil_bulat(dummy)
          CALL ambil_real(dummy_r, ada)
       END DO
       IF (kv == 8)  kol_nit = vv
       IF (kv == 4)  kol_fos = vv
       IF (kv == 11) kol_klo = vv
    END DO

    ! stasiun tanpa variabel yang dibutuhkan tidak perlu diuraikan lagi
    IF ((kol_nit == 0 .OR. kol_fos == 0) .AND. kol_klo == 0) RETURN
    IF (.NOT. ada_lat .OR. .NOT. ada_lon) RETURN

    ! ----- lewati data karakter, header sekunder, header biologi
    DO hh = 1, 3
       IF (buf(ip:ip) == '0') THEN
          ip = ip + 1
       ELSE
          CALL ubah(ip, 1, w)
          ip = ip + 1
          CALL ubah(ip, w, tot)
          ip = ip + w + tot
       END IF
    END DO

    ! ----- data tiap kedalaman: ambil nilai terdangkal <= dep_maks, flag = 0
    d_nit = 999.0
    d_fos = 999.0
    d_klo = 999.0
    v_nit = -9.0
    v_fos = -9.0
    v_klo = -9.0
    DO lv = 1, nlev
       CALL ambil_real(dep0, ada)
       IF (ada) THEN
          ip = ip + 2                    ! flag kedalaman
          DO vv = 1, nvar
             CALL ambil_real(v, ada_v)
             IF (ada_v) THEN
                fl = buf(ip:ip)          ! flag mutu nilai (0 = lolos)
                ip = ip + 2              ! flag mutu + flag penyedia data
                IF (fl == '0' .AND. dep0 <= dep_maks) THEN
                   IF (vv == kol_nit .AND. dep0 < d_nit) THEN
                      d_nit = dep0
                      v_nit = v
                   END IF
                   IF (vv == kol_fos .AND. dep0 < d_fos) THEN
                      d_fos = dep0
                      v_fos = v
                   END IF
                   IF (vv == kol_klo .AND. dep0 < d_klo) THEN
                      d_klo = dep0
                      v_klo = v
                   END IF
                END IF
             END IF
          END DO
       END IF
    END DO

    ! ----- simpan bila terpakai
    ok_nut = (d_nit < 900.0 .AND. d_fos < 900.0)
    ok_klo = (d_klo < 900.0)
    IF ((ok_nut .OR. ok_klo) .AND. n < maks) THEN
       n = n + 1
       WRITE(nomor,'(I9)') idcast
       kode(n)    = negara // ADJUSTL(nomor)
       tahun(n)   = thn
       bulan(n)   = bln
       tanggal(n) = tgl
       lintang(n) = lat0
       bujur(n)   = lon0
       IF (ok_nut) THEN
          nitrat(n) = v_nit
          fosfat(n) = v_fos
       ELSE
          nitrat(n) = -9.0
          fosfat(n) = -9.0
       END IF
       IF (ok_klo) THEN
          klorofil(n) = v_klo
       ELSE
          klorofil(n) = -9.0
       END IF
    END IF
  END SUBROUTINE proses_cast

END PROGRAM cek_nutrien_alga