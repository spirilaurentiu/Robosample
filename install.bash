SITE_PACKAGES="$(python -c "import sysconfig; print(sysconfig.get_path('purelib'))")"
echo "${PWD}/bin" > "${SITE_PACKAGES}/robosample_bin.pth"
cp tools/flexor*py bin/
cp tools/process_flex.py bin/
cp tools/batstat.py bin/
rm bin/robosample*.so
cp buildpy/robosample.*.so bin/robosample.so
echo "Installation complete."
