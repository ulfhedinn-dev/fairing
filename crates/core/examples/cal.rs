use fairing_core::*;
fn main(){
 let grid=Grid{nx:320,ny:160}; let re:f64=std::env::args().nth(1).unwrap().parse().unwrap();
 let mut setup=Setup::at_reynolds(grid,24.0,re,0.1,Tunnel::Moving); setup.mirror=true;
 let c=[120.3,79.5];
 let mut f=Flow::<f32>::empty(setup);
 for a in [12.0,14.,15.0,20.0] {
  let s=Shape::ellipse(c,a,144./a,200); f.set_shape(&s).unwrap();
  let mut acc=Anderson::new(10); f.residual(); let mut h=vec![];
  for _ in 0..150 { let r=f.advance(&mut acc); h.push((r,f.force()[0])); }
  let ex=h[149].1; print!("a={a}: ");
  let mut next=1e-2;
  for k in 5..150 { let w=&h[k-4..=k]; let sp=(w.iter().map(|x|x.1).fold(f64::MIN,f64::max)-w.iter().map(|x|x.1).fold(f64::MAX,f64::min))/ex;
   if sp<next { print!(" [{} sp {:.0e} err {:+.0e} r {:.0e}]",(k+1)*100,sp,(h[k].1-ex)/ex,h[k].0); next=sp/3.0; } }
  println!();
 }
}
