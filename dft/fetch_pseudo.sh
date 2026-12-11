#!/bin/zsh
# Download the pseudopotentials into pseudo/ (pslibrary 1.0.0 PAW) and pseudo_gbrv/
# (GBRV ultrasoft) and check them against the SHA-256 sums of the files used here.
# Run from dft/.
set -e
mkdir -p pseudo pseudo_gbrv
curl -sSf -o pseudo/Cr.pbe-spn-kjpaw_psl.1.0.0.UPF https://pseudopotentials.quantum-espresso.org/upf_files/Cr.pbe-spn-kjpaw_psl.1.0.0.UPF
curl -sSf -o pseudo/La.pbe-spfn-kjpaw_psl.1.0.0.UPF https://pseudopotentials.quantum-espresso.org/upf_files/La.pbe-spfn-kjpaw_psl.1.0.0.UPF
curl -sSf -o pseudo/O.pbe-n-kjpaw_psl.1.0.0.UPF https://pseudopotentials.quantum-espresso.org/upf_files/O.pbe-n-kjpaw_psl.1.0.0.UPF
curl -sSf -o pseudo/Y.pbe-spn-kjpaw_psl.1.0.0.UPF https://pseudopotentials.quantum-espresso.org/upf_files/Y.pbe-spn-kjpaw_psl.1.0.0.UPF
curl -sSf -o pseudo_gbrv/cr_pbe_v1.5.uspp.F.UPF https://www.physics.rutgers.edu/gbrv/cr_pbe_v1.5.uspp.F.UPF
curl -sSf -o pseudo_gbrv/la_pbe_v1.uspp.F.UPF https://www.physics.rutgers.edu/gbrv/la_pbe_v1.uspp.F.UPF
curl -sSf -o pseudo_gbrv/o_pbe_v1.2.uspp.F.UPF https://www.physics.rutgers.edu/gbrv/o_pbe_v1.2.uspp.F.UPF
curl -sSf -o pseudo_gbrv/y_pbe_v1.4.uspp.F.UPF https://www.physics.rutgers.edu/gbrv/y_pbe_v1.4.uspp.F.UPF
shasum -a 256 -c <<'SUMS'
b47d605445bf58a064315dfe9c30b40a526851bcefb675112f5dac8693ceccbb  pseudo/Cr.pbe-spn-kjpaw_psl.1.0.0.UPF
f5b4631076f234055f8f79af0198fd544cb6cadcd097a848381e9866b9a7ca9d  pseudo/La.pbe-spfn-kjpaw_psl.1.0.0.UPF
6d4f573d1f5d8fab1d334ed76fefbac21fdbb2c406af7f85ab8c6aab0e84ccc0  pseudo/O.pbe-n-kjpaw_psl.1.0.0.UPF
a584451b8fcc2ca9775e323d7f4d378746b54713d497f219b1cf2e01bbbcd741  pseudo/Y.pbe-spn-kjpaw_psl.1.0.0.UPF
c7449bbfea358d76832cf2f7b43dc89101ead6891806773121bfaa93a140f6de  pseudo_gbrv/cr_pbe_v1.5.uspp.F.UPF
9b616892b1e73cb3a8611ee076157655fc12e4bca3c88eddef0e3fba2f97d604  pseudo_gbrv/la_pbe_v1.uspp.F.UPF
0640f61fa934269f2500e1cb91f01e48c1d0c3c4ce924f62c2ab35567cfdea41  pseudo_gbrv/o_pbe_v1.2.uspp.F.UPF
b762ae484e6d84e502a025453005181d6a4512982b0f65b8ec34aa9512b9eef1  pseudo_gbrv/y_pbe_v1.4.uspp.F.UPF
SUMS
