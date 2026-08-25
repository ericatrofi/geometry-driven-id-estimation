

- fare un check di id_est: devo usare la wasserstein, o sinkhorn/sinkhornD? -> sia per euclidean che per graph
devo infatti capire se usare per entrambi wass LP o wass Sinkhorn (quindi se dover rifare tutto)


## valutazione tempo di algoritmi di wasserstein 
algoritmi wasserstein: facciamo una quick comparison tra gli algoritmi LP e sinkhorn based 

```{r}
Unit: milliseconds
     expr         min          lq        mean      median          uq
  LP_eucl    473.8383    473.8383    473.8383    473.8383    473.8383
  SK_eucl  22896.0595  22896.0595  22896.0595  22896.0595  22896.0595
 LP_graph 170794.9900 170794.9900 170794.9900 170794.9900 170794.9900
 SK_graph 103454.3447 103454.3447 103454.3447 103454.3447 103454.3447
```

- LP per graph con wassersteinD manco funziona quindi sinkhornD
- c'e' solo da capire se usare sinkhornD per euclidean

# comparison vari wasserstein 
- scriviamo wasserstein sliced 
- scriviamo wasserstein bootstrap
    per questi faccio tabella, calcolo wass e metto di fianco valore ID (per diversi N e diversi d?)

OPZIONI:
    - o faccio plot con vari tipi di wasserstein come fa il bro
    - o faccio piccola tabella su come ID est cambia per vari wass 



come modificare funzione?
- id est -> wasserstein=NULL e if wasserstein = sliced {sliced}, if wasserstein = boot
- id graph -> if knn= {} else {compute knn} 
    e stessa cosa del graph

altrimenti unica funzione con id(... distance = c(euclidean, ))


- vediamo se funzionano 
- poi li testiamo insieme a:
   per eucl -> was LP, sinkhorn, sliced, boostrap 
   per graph _> LP, sinkhorn

- lo faccio su un ds reale o su ds simulati? 

tabella?

                id eucl                             id was 
        was     sliced      bootstrap       was     sliced      boostrap
id
time 


# hyperball
-> con generate_datasets il graph based overestima. facendo 
`




agride = data.return_ids_kstar_gride(Dthr=d_thr[8],n_iter=10)