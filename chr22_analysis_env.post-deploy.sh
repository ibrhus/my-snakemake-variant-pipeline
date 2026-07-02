#!/usr/bin/env bash
oc config metrics No || true
printf 'No\n' | oc module install-base
printf 'y\n'  | oc module install civic
printf 'y\n'  | oc module install clinvar
printf 'y\n'  | oc module install pharmgkb
printf 'y\n'  | oc module install wgcivic wgclinvar wgpharmgkb