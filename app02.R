library(shiny)
library(bslib)
library(plotly)
library(datasauRus)

col_point <- "rgba(37, 99, 235, 0.82)"
col_point_line <- "rgba(29, 78, 216, 0.95)"
col_outlier <- "rgba(220, 38, 38, 0.90)"
col_outlier_line <- "rgba(153, 27, 27, 1)"
col_lm <- "rgba(220, 38, 38, 0.80)"
col_summary <- "rgba(217, 119, 6, 0.92)"
col_muted <- "rgba(100, 116, 139, 0.45)"
col_bar_solid <- "rgba(100, 116, 139, 0.65)"
col_bar_faded <- "rgba(148, 163, 184, 0.20)"
col_transparent <- "rgba(0, 0, 0, 0)"

fmt_num <- function(x, digits = 2) {
  formatC(x, format = "f", digits = digits, decimal.mark = ",")
}

fmt_p <- function(p) {
  ifelse(
    p < 0.001,
    gsub("\\.", ",", formatC(p, format = "e", digits = 1)),
    formatC(p, format = "f", digits = 3, decimal.mark = ",")
  )
}

anscombe_meta <- list(
  I = list(
    label = "Conjunto I — Relação linear",
    short = "I: Linear",
    story = paste(
      "Nuvem linear bem-comportada com dispersão homogênea ao redor da reta.",
      "Neste único caso, média, desvio-padrão, correlação (r = 0,82) e regressão linear resumem bem os dados."
    )
  ),
  II = list(
    label = "Conjunto II — Curva não linear",
    short = "II: Curva",
    story = paste(
      "Relação quadrática exata, sem ruído aleatório. A correlação linear parece alta (r = 0,82),",
      "mas ajustar uma reta erra sistematicamente: superestima nas extremidades e subestima no centro."
    )
  ),
  III = list(
    label = "Conjunto III — Outlier vertical",
    short = "III: Outlier",
    story = paste(
      "Dez pontos seguem uma reta perfeita, mas um único outlier em Y (x = 13; y = 12,74, em vermelho)",
      "inclina a reta de regressão para cima e derruba a correlação de Pearson de 1,00 para 0,82."
    )
  ),
  IV = list(
    label = "Conjunto IV — Alta alavancagem",
    short = "IV: Alavancagem",
    story = paste(
      "Dez observações têm exatamente x = 8, sem tendência alguma entre X e Y.",
      "Um único ponto distante em x = 19 (em vermelho) exerce alta alavancagem e fabrica sozinho r = 0,82 e p = 0,002."
    )
  )
)

datasaurus_meta <- list(
  dino = list(
    label = "Dinossauro (Datasaurus original)",
    short = "Dinossauro",
    story = paste(
      "O Datasaurus criado por Alberto Cairo (2016): 142 pontos formam um T-Rex,",
      "mas compartilham a mesma média, desvio-padrão e correlação quase nula (r = −0,06) dos demais conjuntos."
    )
  ),
  star = list(
    label = "Estrela",
    short = "Estrela",
    story = paste(
      "Pontos concentrados nas cinco pontas de uma estrela.",
      "O centroide (x̄ = 54,3; ȳ = 47,8) cai em uma região central praticamente vazia."
    )
  ),
  bullseye = list(
    label = "Alvo (anéis concêntricos)",
    short = "Alvo",
    story = paste(
      "Dois anéis concêntricos bem definidos. Existe forte dependência geométrica entre X e Y,",
      "mas como ela não é linear, a correlação de Pearson é próxima de zero (r = −0,07)."
    )
  ),
  circle = list(
    label = "Círculo",
    short = "Círculo",
    story = paste(
      "Todos os pontos estão na borda e nenhum no interior — exatamente onde a média (x̄, ȳ)",
      "sugeriria estar o 'valor típico' da amostra."
    )
  ),
  x_shape = list(
    label = "Formato em X",
    short = "Formato X",
    story = paste(
      "Duas diagonais fortes e opostas (uma crescente e outra decrescente) que se cruzam",
      "e se anulam na correlação linear global (r = −0,06)."
    )
  ),
  h_lines = list(
    label = "Faixas horizontais",
    short = "Faixas horiz.",
    story = paste(
      "Cinco níveis discretos em Y. Média e desvio-padrão tratam a variável como contínua e unimodal,",
      "ocultando a estratificação evidente dos dados."
    )
  ),
  v_lines = list(
    label = "Faixas verticais",
    short = "Faixas vert.",
    story = paste(
      "Cinco colunas estreitas em X. Sem o gráfico de dispersão,",
      "nada nas estatísticas-resumo indica que X foi medido ou agrupado em cinco faixas."
    )
  ),
  high_lines = list(
    label = "Duas faixas horizontais",
    short = "Duas horiz.",
    story = paste(
      "Distribuição fortemente bimodal em Y, separada por um grande vão central.",
      "A média (47,8) cai justamente onde não existe nenhuma observação."
    )
  ),
  wide_lines = list(
    label = "Duas faixas verticais",
    short = "Duas vert.",
    story = paste(
      "Dois grupos separados em X por um amplo espaço vazio no meio,",
      "onde o centroide x̄ = 54,3 fica posicionado sem representar nenhum dos grupos."
    )
  ),
  dots = list(
    label = "Grade de nove aglomerados",
    short = "Grade 3×3",
    story = paste(
      "Nove subpopulações distintas dispostas em uma grade 3×3.",
      "Os resumos globais fundem todos os clusters em uma única média e um único desvio-padrão."
    )
  ),
  slant_up = list(
    label = "Faixas inclinadas crescentes",
    short = "Inclinadas (+)",
    story = paste(
      "Dentro de cada uma das cinco faixas paralelas, Y cresce com X; porém, no conjunto,",
      "a inclinação global é levemente negativa (r = −0,07) — uma ilustração visual do Paradoxo de Simpson."
    )
  ),
  slant_down = list(
    label = "Faixas inclinadas decrescentes",
    short = "Inclinadas (−)",
    story = paste(
      "Cinco faixas paralelas com forte inclinação negativa interna,",
      "mas posicionadas de forma que a reta de regressão global pareça quase plana."
    )
  ),
  away = list(
    label = "Anel disperso (Away)",
    short = "Anel disperso",
    story = paste(
      "Pontos empurrados para as bordas com um vazio circular no centro,",
      "novamente deixando a média (x̄, ȳ) longe das observações reais."
    )
  )
)

build_anscombe <- function() {
  raw <- datasets::anscombe
  ids <- c("I", "II", "III", "IV")
  out <- lapply(seq_along(ids), function(i) {
    id <- ids[i]
    x <- raw[[paste0("x", i)]]
    y <- raw[[paste0("y", i)]]
    ord <- order(x, y)
    x <- x[ord]
    y <- y[ord]
    special <- if (id == "III") {
      abs(y - 12.74) < 0.01
    } else if (id == "IV") {
      x > 18
    } else {
      rep(FALSE, length(x))
    }
    note <- ifelse(
      special & id == "III",
      "<br><b>Outlier vertical:</b> desvia a reta e reduz r de 1,00 para 0,82.",
      ifelse(
        special & id == "IV",
        "<br><b>Alta alavancagem:</b> define sozinho a inclinação da reta.",
        ""
      )
    )
    data.frame(
      dataset = id,
      x = x,
      y = y,
      is_special = special,
      note = note,
      stringsAsFactors = FALSE
    )
  })
  names(out) <- ids
  out
}

build_datasaurus <- function() {
  raw <- datasauRus::datasaurus_dozen
  preferred <- names(datasaurus_meta)
  available <- unique(as.character(raw$dataset))
  ids <- c(intersect(preferred, available), setdiff(available, preferred))
  out <- lapply(ids, function(id) {
    sub_df <- raw[raw$dataset == id, , drop = FALSE]
    ord <- order(sub_df$x, sub_df$y)
    data.frame(
      dataset = id,
      x = sub_df$x[ord],
      y = sub_df$y[ord],
      is_special = FALSE,
      note = "",
      stringsAsFactors = FALSE
    )
  })
  names(out) <- ids
  out
}

collections <- list(
  anscombe = list(
    name = "Quarteto de Anscombe (1973)",
    data = build_anscombe(),
    meta = anscombe_meta,
    x_range = c(2, 20),
    y_range = c(2, 14),
    pt_size = 10,
    grid_nrows = 2,
    grid_ncols = 2,
    bar_ids = c("I", "II", "III", "IV")
  ),
  datasaurus = list(
    name = "Datasaurus Dozen (2017)",
    data = build_datasaurus(),
    meta = datasaurus_meta,
    x_range = c(5, 105),
    y_range = c(-5, 108),
    pt_size = 7,
    grid_nrows = 4,
    grid_ncols = 4,
    bar_ids = c("dino", "star", "bullseye", "h_lines", "high_lines", "dots")
  )
)

ds_meta <- function(col_id, ds_id) {
  m <- collections[[col_id]]$meta[[ds_id]]
  if (is.null(m)) {
    list(label = ds_id, short = ds_id, story = "")
  } else {
    m
  }
}

ds_choices <- function(col_id) {
  ids <- names(collections[[col_id]]$data)
  stats::setNames(ids, vapply(ids, \(id) ds_meta(col_id, id)$label, character(1)))
}

calc_stats <- function(d) {
  fit <- stats::lm(y ~ x, data = d)
  cf <- unname(stats::coef(fit))
  sm <- summary(fit)
  list(
    n = nrow(d),
    mx = mean(d$x),
    sx = stats::sd(d$x),
    my = mean(d$y),
    sy = stats::sd(d$y),
    med_x = stats::median(d$x),
    iqr_x = stats::IQR(d$x),
    med_y = stats::median(d$y),
    iqr_y = stats::IQR(d$y),
    r = stats::cor(d$x, d$y),
    rho = suppressWarnings(stats::cor(d$x, d$y, method = "spearman")),
    a = cf[1],
    b = cf[2],
    r2 = sm$r.squared,
    p_slope = sm$coefficients[2, 4]
  )
}

main_view_state <- function(col_id, ds_id, reveal, show_lm, show_summary) {
  col_obj <- collections[[col_id]]
  d <- col_obj$data[[ds_id]]
  st <- calc_stats(d)
  xr <- col_obj$x_range
  yhat <- st$a + st$b * d$x
  resid <- d$y - yhat

  hover_pts <- sprintf(
    "<b>Observação</b><br>x = %s | y = %s<br>ŷ linear = %s (resíduo = %s)%s",
    fmt_num(d$x),
    fmt_num(d$y),
    fmt_num(yhat),
    fmt_num(resid),
    d$note
  )

  hover_centroid <- rep(
    sprintf(
      "<b>Centroide (x̄, ȳ)</b><br>Média X = %s (DP = %s)<br>Média Y = %s (DP = %s)",
      fmt_num(st$mx),
      fmt_num(st$sx),
      fmt_num(st$my),
      fmt_num(st$sy)
    ),
    2
  )

  hover_lm <- rep(
    sprintf(
      "<b>Regressão linear</b><br>y = %s %s %s·x<br>r = %s | R² = %s | p = %s",
      fmt_num(st$a),
      if (st$b >= 0) "+" else "−",
      fmt_num(abs(st$b)),
      fmt_num(st$r),
      fmt_num(st$r2),
      fmt_p(st$p_slope)
    ),
    2
  )

  list(
    lm_x = xr,
    lm_y = st$a + st$b * xr,
    lm_color = if (show_lm) col_lm else col_transparent,
    lm_text = if (show_lm) hover_lm else c("", ""),
    lm_hover = if (show_lm) "text" else "skip",
    sdx_x = c(st$mx - st$sx, st$mx + st$sx),
    sdx_y = c(st$my, st$my),
    sdy_x = c(st$mx, st$mx),
    sdy_y = c(st$my - st$sy, st$my + st$sy),
    cen_x = c(st$mx, st$mx),
    cen_y = c(st$my, st$my),
    sum_color = if (show_summary) col_summary else col_transparent,
    cen_line = if (show_summary) "#ffffff" else col_transparent,
    cen_text = if (show_summary) hover_centroid else c("", ""),
    cen_hover = if (show_summary) "text" else "skip",
    pt_x = d$x,
    pt_y = d$y,
    pt_color = if (reveal) {
      ifelse(d$is_special, col_outlier, col_point)
    } else {
      rep(col_transparent, nrow(d))
    },
    pt_line = if (reveal) {
      ifelse(d$is_special, col_outlier_line, col_point_line)
    } else {
      rep(col_transparent, nrow(d))
    },
    pt_text = if (reveal) hover_pts else rep("", nrow(d)),
    pt_hover = if (reveal) "text" else "skip"
  )
}

ref_table <- function(header, rows) {
  tags$table(
    class = "table table-sm align-middle w-auto",
    tags$thead(tags$tr(lapply(header, tags$th))),
    tags$tbody(lapply(rows, \(r) tags$tr(lapply(r, tags$td))))
  )
}

guide_md <- list(
  anscombe_lessons = "
Em 1973, o estatístico **Francis J. Anscombe** construiu quatro conjuntos de apenas
11 pares *(x, y)* para combater uma crença comum na época: a de que *\"cálculos
numéricos são exatos, enquanto gráficos são grosseiros\"*. Nos quatro conjuntos,
as médias, os desvios-padrão, a correlação de Pearson (*r* = 0,82), a reta de
regressão (*y* = 3,00 + 0,50*x*), o *R*<sup>2</sup> (0,67) e o p-valor da inclinação
(*p* = 0,002) coincidem até as casas decimais usuais — mas cada conjunto conta
uma história estatística completamente diferente:
",
  history = "
**De 4 para 13 conjuntos (e infinitos outros).** Quatro décadas depois de Anscombe,
em 2016, o jornalista e designer de visualização **Alberto Cairo** criou o
*Datasaurus*: um gráfico de dispersão em formato de T-Rex para lembrar seus alunos
de nunca confiar apenas em estatísticas-resumo.

Em 2017, **Justin Matejka** e **George Fitzmaurice** generalizaram a ideia usando
*simulated annealing* (recozimento simulado): um algoritmo que parte de uma nuvem
de pontos e move cada observação aos poucos em direção a qualquer desenho-alvo
(estrela, círculo, alvo, faixas, X), aceitando apenas movimentos que preservem a
média, o desvio-padrão e a correlação de Pearson até a segunda casa decimal. O
resultado é o **Datasaurus Dozen**: 13 estruturas radicalmente distintas com o
mesmo \"RG estatístico\".

A implicação prática vai além da curiosidade matemática: quanto **maior** o banco
de dados, mais graus de liberdade existem para que distribuições multimodais,
artefatos de coleta, subpopulações ou falhas de instrumento se escondam atrás de
médias e p-valores aparentemente normais.
",
  what_stats_miss = "
Cada medida-resumo projeta os dados em um único número e, ao fazer isso, descarta
quase toda a geometria da amostra:

- **Média e desvio-padrão** descrevem o centro de gravidade e a dispersão global,
  que funcionam bem para distribuições unimodais e simétricas. Em distribuições
  bimodais (`Duas faixas`) ou anulares (`Círculo`, `Estrela`), a média cai
  exatamente no vazio onde não há dados.
- **Mediana e intervalo interquartil (IQR)** são resistentes a outliers isolados
  (como nos Conjuntos III e IV de Anscombe), mas continuam cegos a múltiplos
  aglomerados ou padrões bidimensionais.
- **Correlação de Pearson (*r*) e *R*<sup>2</sup>** medem exclusivamente o grau de associação
  *linear*. Um *r* alto não garante linearidade (Conjunto II é uma parábola), e um
  *r* ≈ 0 **não significa ausência de relação**: em `Círculo` e `Alvo`, *X* e
  *Y* estão fortemente acoplados de forma não linear, mas *r* = −0,07.
- **Correlação global vs. subgrupos (Paradoxo de Simpson).** Em `Faixas inclinadas
  crescentes` (`slant_up`), *Y* aumenta com *X* dentro de cada faixa paralela, mas
  a correlação agregada de todos os pontos é levemente negativa.
",
  better_charts = "
Na literatura biomédica e experimental, o hábito de resumir variáveis contínuas
apenas com **gráficos de barras e barras de erro** (*dynamite plots*) produz o
mesmo ponto cego do Quarteto de Anscombe: amostras simétricas, assimétricas,
bimodais ou com outliers geram barras idênticas. Desde o trabalho clássico de
**Weissgerber e colaboradores (2015)**, diversos periódicos científicos passaram a
recomendar — ou exigir — gráficos que mostrem a distribuição real das observações.
",
  references = "
- Anscombe FJ. Graphs in statistical analysis. *The American Statistician*.
  1973;27(1):17-21. doi:10.1080/00031305.1973.10478966.
- Cairo A. Download the Datasaurus: never trust summary statistics alone; always
  visualize your data. *The Functional Art* (blog). 2016.
- Matejka J, Fitzmaurice G. Same stats, different graphs: generating datasets with
  varied appearance and identical statistics through simulated annealing.
  *Proceedings of the 2017 CHI Conference on Human Factors in Computing Systems*.
  2017:1290-1294. doi:10.1145/3025453.3025912.
- Weissgerber TL, Milic NM, Winham SJ, Garovic VD. Beyond bar and line graphs:
  time for a new data presentation paradigm. *PLOS Biology*. 2015;13(4):e1002128.
  doi:10.1371/journal.pbio.1002128.
- Tufte ER. *The Visual Display of Quantitative Information*. 2nd ed. Cheshire, CT:
  Graphics Press; 2001.
"
)

ui <- page_sidebar(
  title = "Mesmos números, histórias opostas: por que visualizar os dados",
  theme = bs_theme(version = 5),
  fillable = FALSE,
  sidebar = sidebar(
    width = 330,
    div(
      class = "p-3 rounded border border-primary-subtle bg-primary-subtle fw-semibold",
      input_switch(
        "reveal",
        "Revelar observações individuais",
        value = FALSE
      )
    ),
    p(
      class = "small text-muted",
      "Desligado: exibe apenas o resumo estatístico (centroide ± 1 DP e reta de regressão).",
      "Ligado: revela os pontos reais que produziram esses números."
    ),
    radioButtons(
      "collection",
      "Coleção de dados",
      choices = c(
        "Quarteto de Anscombe (1973)" = "anscombe",
        "Datasaurus Dozen (2017)" = "datasaurus"
      ),
      selected = "anscombe"
    ),
    conditionalPanel(
      condition = "input.collection == 'anscombe'",
      radioButtons(
        "ds_anscombe",
        "Conjunto em destaque",
        choices = ds_choices("anscombe"),
        selected = "I"
      )
    ),
    conditionalPanel(
      condition = "input.collection == 'datasaurus'",
      selectInput(
        "ds_datasaurus",
        "Conjunto em destaque",
        choices = ds_choices("datasaurus"),
        selected = "dino"
      )
    ),
    actionButton(
      "next_ds",
      "Próximo conjunto →",
      class = "btn-outline-primary"
    ),
    accordion(
      open = FALSE,
      accordion_panel(
        "Camadas do resumo estatístico",
        checkboxInput(
          "show_summary",
          "Centroide (x̄, ȳ) e barras de ±1 DP",
          value = TRUE
        ),
        checkboxInput(
          "show_lm",
          "Reta de regressão linear",
          value = TRUE
        )
      )
    ),
    p(
      class = "small text-muted",
      "Troque de conjunto com o interruptor desligado e veja que os números e a reta não mudam.",
      "Depois, ligue o interruptor e clique em \"Próximo conjunto →\"."
    )
  ),
  navset_underline(
    id = "tab",
    nav_panel(
      "Exploração",
      class = "pt-3",
      layout_column_wrap(
        width = 1 / 3,
        fill = FALSE,
        value_box(
          title = "Variável X (média ± DP)",
          value = textOutput("vb_x"),
          p(textOutput("vb_x_sub", inline = TRUE)),
          theme = "primary"
        ),
        value_box(
          title = "Variável Y (média ± DP)",
          value = textOutput("vb_y"),
          p(textOutput("vb_y_sub", inline = TRUE)),
          theme = "info"
        ),
        value_box(
          title = "Correlação linear (Pearson)",
          value = textOutput("vb_cor"),
          p(textOutput("vb_lm_sub", inline = TRUE)),
          theme = "secondary"
        )
      ),
      card(
        full_screen = TRUE,
        height = "580px",
        card_header(textOutput("plot_title")),
        plotlyOutput("main_plot"),
        card_footer(class = "small", textOutput("explanation"))
      ),
      card(
        full_screen = TRUE,
        height = "680px",
        card_header(textOutput("grid_title")),
        plotlyOutput("grid_plot"),
        card_footer(class = "small", textOutput("grid_footer"))
      ),
      card(
        card_header("Por que tabelas de resumo não substituem o gráfico?"),
        uiOutput("justification")
      )
    ),
    nav_panel(
      "Armadilhas e boas práticas",
      class = "pt-3",
      card(
        full_screen = TRUE,
        height = "560px",
        card_header(textOutput("bar_title")),
        plotlyOutput("bar_trap"),
        card_footer(
          class = "small",
          "Comparação da variável Y nos grupos da coleção atual. Use o interruptor 'Revelar observações individuais' na barra lateral para sobrepor os dados reais às barras de média ± DP."
        )
      ),
      card(
        card_header("As quatro lições do Quarteto de Anscombe (1973)"),
        markdown(guide_md$anscombe_lessons),
        ref_table(
          c("Conjunto", "Estrutura real", "O que engana nos resumos", "Conduta adequada"),
          list(
            c(
              "I",
              "Relação linear com variação homogênea",
              "Nada: os pressupostos lineares são razoáveis",
              "Regressão linear simples e média ± DP funcionam bem"
            ),
            c(
              "II",
              "Parábola perfeita (relação quadrática)",
              "r = 0,82 e p = 0,002 sugerem ótimo ajuste linear",
              "Inspecionar dispersão e resíduos; ajustar modelo não linear/polinomial"
            ),
            c(
              "III",
              "Reta perfeita + 1 outlier vertical em Y",
              "Um único ponto reduz r (de 1,00 para 0,82) e inclina a reta",
              "Investigar a observação discrepante ou usar regressão/correlação robusta"
            ),
            c(
              "IV",
              "X constante (x = 8) + 1 ponto extremo (x = 19)",
              "Um único ponto de alta alavancagem cria r = 0,82 artificialmente",
              "Checar alavancagem (distância de Cook) e não inferir tendência sem variação em X"
            )
          )
        )
      ),
      card(
        card_header("Do Quarteto ao Datasaurus Dozen: mesma estatística, qualquer forma"),
        markdown(guide_md$history)
      ),
      card(
        card_header("O que cada estatística-resumo enxerga — e o que ela ignora"),
        markdown(guide_md$what_stats_miss)
      ),
      card(
        card_header("Gráficos que escondem vs. gráficos que revelam"),
        markdown(guide_md$better_charts),
        ref_table(
          c("Situação", "Evitar como única visão", "Preferir"),
          list(
            c(
              "Comparar grupos com amostra pequena ou moderada (n < 50)",
              "Gráfico de barras com média ± DP/EPM (dynamite plot)",
              "Pontos individuais (strip/beeswarm) com mediana ou média destacada"
            ),
            c(
              "Comparar grupos maiores (n ≥ 50)",
              "Apenas barra de média ou apenas boxplot isolado",
              "Violino ou raincloud plot + boxplot/quartis (revela multimodalidade)"
            ),
            c(
              "Avaliar associação entre duas variáveis contínuas",
              "Reportar somente r, R² e p-valor em tabela",
              "Gráfico de dispersão + análise de resíduos e checagem de pontos influentes"
            ),
            c(
              "Dados com possíveis subpopulações ou bateladas",
              "Média e regressão agregadas sem estratificação",
              "Facetas (small multiples) ou cores por subgrupo para evitar Paradoxo de Simpson"
            )
          )
        )
      ),
      card(
        card_header("Referências"),
        markdown(guide_md$references)
      )
    )
  )
)

server <- function(input, output, session) {
  active_ds <- reactive({
    col_id <- input$collection
    raw_ds <- if (col_id == "anscombe") input$ds_anscombe else input$ds_datasaurus
    valid <- names(collections[[col_id]]$data)
    if (is.null(raw_ds) || !raw_ds %in% valid) valid[1] else raw_ds
  })

  observeEvent(input$next_ds, {
    col_id <- input$collection
    ids <- names(collections[[col_id]]$data)
    cur <- active_ds()
    idx <- match(cur, ids)
    nxt <- ids[(idx %% length(ids)) + 1L]
    if (col_id == "anscombe") {
      updateRadioButtons(session, "ds_anscombe", selected = nxt)
    } else {
      updateSelectInput(session, "ds_datasaurus", selected = nxt)
    }
  })

  current_stats <- reactive({
    col_id <- input$collection
    ds_id <- active_ds()
    calc_stats(collections[[col_id]]$data[[ds_id]])
  })

  output$vb_x <- renderText({
    st <- current_stats()
    sprintf("%s ± %s", fmt_num(st$mx), fmt_num(st$sx))
  })

  output$vb_x_sub <- renderText({
    st <- current_stats()
    if (input$reveal) {
      sprintf(
        "n = %d | Mediana = %s (IQR = %s)",
        st$n,
        fmt_num(st$med_x),
        fmt_num(st$iqr_x)
      )
    } else {
      sprintf("n = %d observações neste conjunto", st$n)
    }
  })

  output$vb_y <- renderText({
    st <- current_stats()
    sprintf("%s ± %s", fmt_num(st$my), fmt_num(st$sy))
  })

  output$vb_y_sub <- renderText({
    st <- current_stats()
    if (input$reveal) {
      sprintf(
        "Mediana = %s (IQR = %s)",
        fmt_num(st$med_y),
        fmt_num(st$iqr_y)
      )
    } else {
      "Média e desvio-padrão invariantes na coleção"
    }
  })

  output$vb_cor <- renderText({
    st <- current_stats()
    sprintf("r = %s", fmt_num(st$r))
  })

  output$vb_lm_sub <- renderText({
    st <- current_stats()
    sprintf(
      "y = %s %s %s·x | R² = %s (p = %s)",
      fmt_num(st$a),
      if (st$b >= 0) "+" else "−",
      fmt_num(abs(st$b)),
      fmt_num(st$r2),
      fmt_p(st$p_slope)
    )
  })

  output$plot_title <- renderText({
    meta <- ds_meta(input$collection, active_ds())
    if (input$reveal) {
      sprintf("Dados revelados — %s", meta$label)
    } else {
      sprintf("Visão apenas por resumos — %s", meta$label)
    }
  })

  output$explanation <- renderText({
    col_id <- input$collection
    ds_id <- active_ds()
    meta <- ds_meta(col_id, ds_id)
    n_sets <- length(collections[[col_id]]$data)
    if (!input$reveal) {
      sprintf(
        "Sem os pontos individuais, este conjunto é indistinguível dos outros %d da coleção %s: o centroide, os desvios-padrão e a reta linear permanecem congelados. Ative 'Revelar observações individuais' na barra lateral.",
        n_sets - 1L,
        collections[[col_id]]$name
      )
    } else {
      meta$story
    }
  })

  # Re-renders only when collection changes (11 vs 142 points); dataset switches animate via proxy
  output$main_plot <- renderPlotly({
    col_id <- input$collection
    col_obj <- collections[[col_id]]
    ds_id <- isolate(active_ds())
    s <- main_view_state(
      col_id,
      ds_id,
      isolate(input$reveal),
      isolate(input$show_lm),
      isolate(input$show_summary)
    )

    legend_trace <- function(p, name, mode, color, symbol = "circle", dash = "solid") {
      add_trace(
        p,
        x = c(-999, -999),
        y = c(-999, -999),
        type = "scatter",
        mode = mode,
        name = name,
        hoverinfo = "skip",
        line = list(color = color, width = 2, dash = dash),
        marker = list(size = 9, color = color, symbol = symbol)
      )
    }

    p <- plot_ly() |>
      add_trace(
        x = s$lm_x,
        y = s$lm_y,
        type = "scatter",
        mode = "lines",
        text = s$lm_text,
        hoverinfo = s$lm_hover,
        showlegend = FALSE,
        line = list(color = s$lm_color, width = 2.2, dash = "dash")
      ) |>
      add_trace(
        x = s$sdx_x,
        y = s$sdx_y,
        type = "scatter",
        mode = "lines",
        hoverinfo = "skip",
        showlegend = FALSE,
        line = list(color = s$sum_color, width = 2.5)
      ) |>
      add_trace(
        x = s$sdy_x,
        y = s$sdy_y,
        type = "scatter",
        mode = "lines",
        hoverinfo = "skip",
        showlegend = FALSE,
        line = list(color = s$sum_color, width = 2.5)
      ) |>
      add_trace(
        x = s$cen_x,
        y = s$cen_y,
        type = "scatter",
        mode = "markers",
        text = s$cen_text,
        hoverinfo = s$cen_hover,
        showlegend = FALSE,
        marker = list(
          size = 12,
          symbol = "diamond",
          color = s$sum_color,
          line = list(color = s$cen_line, width = 1.5)
        )
      ) |>
      add_trace(
        x = s$pt_x,
        y = s$pt_y,
        type = "scatter",
        mode = "markers",
        text = s$pt_text,
        hoverinfo = s$pt_hover,
        showlegend = FALSE,
        marker = list(
          size = col_obj$pt_size,
          color = s$pt_color,
          line = list(color = s$pt_line, width = 1)
        )
      ) |>
      legend_trace("Observações individuais", "markers", col_point) |>
      legend_trace("Centroide (x̄, ȳ) ± 1 DP", "lines+markers", col_summary, symbol = "diamond") |>
      legend_trace("Regressão linear", "lines", col_lm, dash = "dash")

    if (col_id == "anscombe") {
      p <- legend_trace(p, "Ponto influente / outlier", "markers", col_outlier)
    }

    p |>
      layout(
        xaxis = list(title = "X", range = col_obj$x_range, zeroline = FALSE),
        yaxis = list(title = "Y", range = col_obj$y_range, zeroline = FALSE),
        legend = list(orientation = "h", y = 1.08)
      ) |>
      config(displayModeBar = FALSE)
  })

  sync_main_plot <- function(duration = 950) {
    col_id <- input$collection
    s <- main_view_state(
      col_id,
      active_ds(),
      input$reveal,
      input$show_lm,
      input$show_summary
    )
    plotlyProxy("main_plot", session) |>
      plotlyProxyInvoke(
        "animate",
        list(
          data = list(
            list(
              x = s$lm_x,
              y = s$lm_y,
              text = s$lm_text,
              hoverinfo = s$lm_hover,
              line = list(color = s$lm_color)
            ),
            list(
              x = s$sdx_x,
              y = s$sdx_y,
              line = list(color = s$sum_color)
            ),
            list(
              x = s$sdy_x,
              y = s$sdy_y,
              line = list(color = s$sum_color)
            ),
            list(
              x = s$cen_x,
              y = s$cen_y,
              text = s$cen_text,
              hoverinfo = s$cen_hover,
              marker = list(
                color = s$sum_color,
                line = list(color = s$cen_line)
              )
            ),
            list(
              x = s$pt_x,
              y = s$pt_y,
              text = s$pt_text,
              hoverinfo = s$pt_hover,
              marker = list(
                color = s$pt_color,
                line = list(color = s$pt_line)
              )
            )
          ),
          traces = list(0L, 1L, 2L, 3L, 4L)
        ),
        list(
          transition = list(duration = duration, easing = "cubic-in-out"),
          frame = list(duration = duration, redraw = TRUE)
        )
      )
  }

  observeEvent(
    list(input$ds_anscombe, input$ds_datasaurus, input$reveal, input$show_lm, input$show_summary),
    ignoreInit = TRUE,
    {
      sync_main_plot(duration = 950)
    }
  )

  observeEvent(input$tab, ignoreInit = TRUE, {
    if (identical(input$tab, "Exploração")) {
      sync_main_plot(duration = 0)
    }
  })

  output$grid_title <- renderText({
    col_obj <- collections[[input$collection]]
    sprintf(
      "Visão panorâmica — todos os %d conjuntos de %s lado a lado",
      length(col_obj$data),
      col_obj$name
    )
  })

  output$grid_footer <- renderText({
    if (input$reveal) {
      "O painel com título em azul corresponde ao conjunto selecionado na barra lateral. Todos compartilham praticamente a mesma reta tracejada e o mesmo centroide."
    } else {
      "Com os pontos ocultos, todos os painéis exibem exatamente a mesma reta e o mesmo centroide ± 1 DP. Ligue o interruptor para comparar as formas reais."
    }
  })

  output$grid_plot <- renderPlotly({
    col_id <- input$collection
    col_obj <- collections[[col_id]]
    sel_id <- active_ds()
    ids <- names(col_obj$data)
    xr <- col_obj$x_range
    yr <- col_obj$y_range
    lbl_x <- xr[1] + 0.04 * diff(xr)
    lbl_y <- yr[2] - 0.03 * diff(yr)

    panels <- lapply(ids, function(id) {
      d <- col_obj$data[[id]]
      st <- calc_stats(d)
      is_sel <- identical(id, sel_id)
      meta <- ds_meta(col_id, id)

      p <- plot_ly()
      if (input$show_lm) {
        p <- add_trace(
          p,
          x = xr,
          y = st$a + st$b * xr,
          type = "scatter",
          mode = "lines",
          hoverinfo = "skip",
          showlegend = FALSE,
          line = list(color = col_lm, width = 1.5, dash = "dash")
        )
      }
      if (input$show_summary) {
        p <- p |>
          add_trace(
            x = c(st$mx - st$sx, st$mx + st$sx, NA, st$mx, st$mx),
            y = c(st$my, st$my, NA, st$my - st$sy, st$my + st$sy),
            type = "scatter",
            mode = "lines",
            hoverinfo = "skip",
            showlegend = FALSE,
            line = list(color = col_summary, width = 1.5)
          ) |>
          add_trace(
            x = st$mx,
            y = st$my,
            type = "scatter",
            mode = "markers",
            hoverinfo = "skip",
            showlegend = FALSE,
            marker = list(size = 7, symbol = "diamond", color = col_summary)
          )
      }
      if (input$reveal) {
        pt_col <- if (is_sel) {
          ifelse(d$is_special, col_outlier, col_point)
        } else {
          ifelse(d$is_special, col_outlier, col_muted)
        }
        p <- add_trace(
          p,
          x = d$x,
          y = d$y,
          type = "scatter",
          mode = "markers",
          hoverinfo = "text",
          text = sprintf("<b>%s</b><br>x = %s | y = %s", meta$short, fmt_num(d$x), fmt_num(d$y)),
          showlegend = FALSE,
          marker = list(size = if (col_id == "anscombe") 6.5 else 4.5, color = pt_col)
        )
      }

      p |>
        layout(
          xaxis = list(range = xr, zeroline = FALSE, showticklabels = FALSE),
          yaxis = list(range = yr, zeroline = FALSE, showticklabels = FALSE),
          annotations = list(list(
            x = lbl_x,
            y = lbl_y,
            xanchor = "left",
            yanchor = "top",
            text = if (is_sel) {
              sprintf("<b>▸ %s</b>", meta$short)
            } else {
              sprintf("<b>%s</b>", meta$short)
            },
            showarrow = FALSE,
            font = list(
              size = 11,
              color = if (is_sel) "rgb(29, 78, 216)" else "#334155"
            ),
            bgcolor = "rgba(255, 255, 255, 0.82)"
          ))
        )
    })

    total_slots <- col_obj$grid_nrows * col_obj$grid_ncols
    if (length(panels) < total_slots) {
      pad <- replicate(
        total_slots - length(panels),
        plotly_empty(type = "scatter", mode = "markers") |>
          layout(
            xaxis = list(visible = FALSE),
            yaxis = list(visible = FALSE)
          ),
        simplify = FALSE
      )
      panels <- c(panels, pad)
    }

    subplot(
      panels,
      nrows = col_obj$grid_nrows,
      margin = 0.02,
      shareX = FALSE,
      shareY = FALSE
    ) |>
      config(displayModeBar = FALSE)
  })

  output$justification <- renderUI({
    col_id <- input$collection
    col_obj <- collections[[col_id]]
    sel_id <- active_ds()
    ids <- names(col_obj$data)

    rows_stats <- lapply(ids, function(id) {
      st <- calc_stats(col_obj$data[[id]])
      list(id = id, label = ds_meta(col_id, id)$short, st = st)
    })

    st1 <- rows_stats[[1]]$st
    intro <- sprintf(
      "
**Os números clássicos contam exatamente a mesma história para todos os %d conjuntos.**
Em **%s**, cada subconjunto possui ***n* = %d** observações com média de X em torno de
**%s** (DP = **%s**), média de Y em torno de **%s** (DP = **%s**) e correlação linear de
Pearson ***r* = %s** (*p* = %s). Se a análise parasse em uma tabela de médias, desvios-padrão
e regressão linear, a conclusão inevitável seria que os %d conjuntos são réplicas do mesmo fenômeno.

**Medidas robustas ajudam, mas ainda não enxergam tudo.** Na tabela abaixo, as seis primeiras
colunas numéricas são praticamente idênticas em todas as linhas. As duas últimas colunas adicionam
a **mediana (IQR) de Y** e a **correlação por postos de Spearman (ρ)** — métricas não
paramétricas que desmascaram algumas anomalias unidimensionais (como o outlier do Conjunto III de
Anscombe, onde ρ = 0,99 contra *r* = 0,82), mas continuam incapazes de distinguir formas
bidimensionais complexas como um dinossauro, uma estrela ou dois círculos concêntricos:
",
      length(ids),
      col_obj$name,
      st1$n,
      fmt_num(st1$mx),
      fmt_num(st1$sx),
      fmt_num(st1$my),
      fmt_num(st1$sy),
      fmt_num(st1$r),
      fmt_p(st1$p_slope),
      length(ids)
    )

    tbl <- tags$table(
      class = "table table-sm align-middle w-auto",
      tags$thead(tags$tr(
        tags$th("Conjunto"),
        tags$th(class = "text-end", "Média X"),
        tags$th(class = "text-end", "DP X"),
        tags$th(class = "text-end", "Média Y"),
        tags$th(class = "text-end", "DP Y"),
        tags$th(class = "text-end", "Pearson (r)"),
        tags$th(class = "text-end", "R²"),
        tags$th(class = "text-end border-start ps-3", "Mediana Y (IQR)"),
        tags$th(class = "text-end", "Spearman (ρ)")
      )),
      tags$tbody(lapply(rows_stats, function(item) {
        st <- item$st
        is_sel <- identical(item$id, sel_id)
        tags$tr(
          class = if (is_sel) "table-primary fw-semibold" else NULL,
          tags$td(item$label),
          tags$td(class = "text-end", fmt_num(st$mx)),
          tags$td(class = "text-end", fmt_num(st$sx)),
          tags$td(class = "text-end", fmt_num(st$my)),
          tags$td(class = "text-end", fmt_num(st$sy)),
          tags$td(class = "text-end", fmt_num(st$r)),
          tags$td(class = "text-end", fmt_num(st$r2)),
          tags$td(
            class = "text-end border-start ps-3",
            sprintf("%s (%s)", fmt_num(st$med_y), fmt_num(st$iqr_y))
          ),
          tags$td(class = "text-end", fmt_num(st$rho))
        )
      }))
    )

    closing <- "
**Regra prática.** Estatísticas-resumo e gráficos não competem entre si: os números
quantificam incerteza e magnitude, enquanto a visualização verifica se essas quantidades
fazem sentido para a forma real dos dados. **Visualize primeiro, modele e resuma depois.**
"

    tagList(markdown(intro), tbl, markdown(closing))
  })

  output$bar_title <- renderText({
    if (input$reveal) {
      "Além das barras: pontos individuais e quartis expõem distribuições ocultas"
    } else {
      "Gráfico de barras (média ± 1 DP): grupos diferentes parecem cópias idênticas"
    }
  })

  output$bar_trap <- renderPlotly({
    col_id <- input$collection
    col_obj <- collections[[col_id]]
    ids <- intersect(col_obj$bar_ids, names(col_obj$data))
    labels <- vapply(ids, \(id) ds_meta(col_id, id)$short, character(1))
    sts <- lapply(ids, \(id) calc_stats(col_obj$data[[id]]))

    means_y <- vapply(sts, \(s) s$my, numeric(1))
    sds_y <- vapply(sts, \(s) s$sy, numeric(1))
    x_pos <- seq_along(ids)

    p <- plot_ly() |>
      add_trace(
        x = x_pos,
        y = means_y,
        type = "bar",
        name = "Média ± 1 DP",
        width = 0.55,
        marker = list(
          color = if (input$reveal) col_bar_faded else col_bar_solid,
          line = list(color = "rgba(71, 85, 105, 0.55)", width = 1)
        ),
        error_y = list(
          type = "data",
          array = sds_y,
          color = "#334155",
          thickness = 1.6,
          width = 6
        ),
        hoverinfo = "text",
        text = sprintf(
          "<b>%s</b><br>Média Y = %s | DP Y = %s",
          labels,
          fmt_num(means_y),
          fmt_num(sds_y)
        )
      )

    if (input$reveal) {
      all_box_x <- numeric(0)
      all_box_y <- numeric(0)
      all_pt_x <- numeric(0)
      all_pt_y <- numeric(0)
      all_pt_col <- character(0)
      all_pt_txt <- character(0)

      for (i in seq_along(ids)) {
        d <- col_obj$data[[ids[i]]]
        n_i <- nrow(d)
        # Deterministic golden-angle offset keeps points readable without random jumps
        jitter_i <- 0.17 * sin(seq_len(n_i) * 2.399963)
        all_box_x <- c(all_box_x, rep(x_pos[i], n_i))
        all_box_y <- c(all_box_y, d$y)
        all_pt_x <- c(all_pt_x, x_pos[i] + jitter_i)
        all_pt_y <- c(all_pt_y, d$y)
        all_pt_col <- c(
          all_pt_col,
          ifelse(d$is_special, col_outlier, col_point)
        )
        all_pt_txt <- c(
          all_pt_txt,
          sprintf(
            "<b>%s</b><br>y = %s (x = %s)%s",
            labels[i],
            fmt_num(d$y),
            fmt_num(d$x),
            d$note
          )
        )
      }

      p <- p |>
        add_trace(
          x = all_box_x,
          y = all_box_y,
          type = "box",
          name = "Mediana e quartis (IQR)",
          width = 0.28,
          boxpoints = FALSE,
          fillcolor = "rgba(255, 255, 255, 0.55)",
          line = list(color = "#1e293b", width = 1.4),
          hoverinfo = "y"
        ) |>
        add_trace(
          x = all_pt_x,
          y = all_pt_y,
          type = "scatter",
          mode = "markers",
          name = "Observações (Y)",
          hoverinfo = "text",
          text = all_pt_txt,
          marker = list(
            size = if (col_id == "anscombe") 8 else 6,
            color = all_pt_col
          )
        )
    }

    y_top <- max(means_y + sds_y, col_obj$y_range[2]) * 1.08
    p |>
      layout(
        xaxis = list(
          title = "Conjunto de dados",
          tickvals = x_pos,
          ticktext = labels,
          range = c(0.4, length(ids) + 0.6)
        ),
        yaxis = list(
          title = "Valores de Y",
          range = c(min(0, col_obj$y_range[1]), y_top),
          zeroline = TRUE
        ),
        legend = list(orientation = "h", y = 1.08),
        barmode = "overlay"
      ) |>
      config(displayModeBar = FALSE)
  })
}

shinyApp(ui, server)
