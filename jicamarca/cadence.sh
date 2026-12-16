set -e
for k in 102 255;do
sed -e "s/const K: usize = 51/const K: usize = $k/;s/smooth-screen.h5/cadence$k.h5/g;s/samples.h5/fineblocks.h5/g;s/p\\[j\\]/p[j*51\/K]/g;s/\.chunks(2)/.chunks(1020\/K)/;s/\.map(|v| C::new(v\\[0\\], v\\[1\\]))/.map(|v| v.chunks_exact(2).map(|q|C::new(q[0],q[1])).sum::<C>())/;s/ \/ 51\.;/ \/ K as f32;/;s/j as f32 - 25\./j as f32 - (K-1) as f32 * 0.5/g;s/11050\./((K*K-1)*K) as f32 * 12./;s/0\.6, 0\.6/0.6, 0.6/" smooth.rs >cadence$k.rs
bash build-jro.sh cadence$k
/tmp/cadence$k >cadence$k.log
done
