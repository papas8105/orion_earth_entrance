library(shiny)

# ============================================================================
# CONSTANTS
# ============================================================================

RE          <- 6371000
MU          <- 3.986004418e14
G0          <- 9.80665
H_ENTRY     <- 121920
H_END       <- 20000
NOSE_RADIUS <- 6.0
SG_K        <- 1.7415e-4

COL_SKIP         <- "#1b6ca8"
COL_DIRECT       <- "#d95f02"
COL_SKIP_LIGHT   <- "#1b6ca84D"
COL_DIRECT_LIGHT <- "#d95f024D"

# ============================================================================
# ATMOSPHERE: US Standard Atmosphere 1976 approximation, log-linear
# ============================================================================

ATM_H <- seq(0, 130, by = 10) * 1000

ATM_RHO <- c(
  1.225, 0.4135, 0.08891, 0.01841, 3.996e-3, 1.027e-3, 3.097e-4,
  8.283e-5, 1.846e-5, 3.416e-6, 5.604e-7, 9.708e-8, 2.222e-8, 8.152e-9
)

ATM_LNRHO <- log(ATM_RHO)

density_vec <- function(h) {
  h <- pmax(as.numeric(h), 0)
  out <- numeric(length(h))
  
  if (length(h) == 0) {
    return(out)
  }
  
  top <- ATM_H[length(ATM_H)]
  above <- h >= top
  
  if (any(above)) {
    out[above] <- exp(
      ATM_LNRHO[length(ATM_LNRHO)] -
        (h[above] - top) / 10000
    )
  }
  
  if (any(!above)) {
    hb <- h[!above]
    i <- findInterval(hb, ATM_H)
    i <- pmin(pmax(i, 1L), length(ATM_H) - 1L)
    
    f <- (hb - ATM_H[i]) / (ATM_H[i + 1] - ATM_H[i])
    
    out[!above] <- exp(
      ATM_LNRHO[i] +
        f * (ATM_LNRHO[i + 1] - ATM_LNRHO[i])
    )
  }
  
  out
}

density <- function(h) density_vec(h)

# ============================================================================
# EQUATIONS OF MOTION
# State: y = c(height, downrange, speed, flight-path angle)
# ============================================================================

entry_derivs <- function(y, beta, LD, sigma_rad) {
  h <- y[1]
  v <- max(y[3], 1)
  gamma <- y[4]
  
  r <- RE + h
  grav <- MU / r^2
  
  q <- 0.5 * density_vec(h) * v^2
  aD <- q / beta
  aL <- LD * aD
  aL_vertical <- aL * cos(sigma_rad)
  
  c(
    v * sin(gamma),
    RE / r * v * cos(gamma),
    -aD - grav * sin(gamma),
    aL_vertical / v +
      (v / r - grav / v) * cos(gamma)
  )
}

# ============================================================================
# S4 CLASSES
# ============================================================================

setClass(
  "Vehicle",
  slots = c(
    beta = "numeric",
    LD = "numeric",
    noseRadius = "numeric"
  )
)

setClass(
  "BankProgram",
  slots = c(
    bank1 = "numeric",
    bank2 = "numeric",
    switchAfterPullUp = "logical"
  )
)

setClass(
  "EntryCase",
  slots = c(
    vehicle = "Vehicle",
    bank = "BankProgram",
    h0 = "numeric",
    v0 = "numeric",
    gamma0 = "numeric",
    tmax = "numeric",
    dt = "numeric"
  )
)

setClass(
  "Trajectory",
  slots = c(
    data = "data.frame",
    label = "character"
  )
)

setGeneric("bankAt", function(object, pulledUp) standardGeneric("bankAt"))
setGeneric("runEntry", function(object, label) standardGeneric("runEntry"))
setGeneric("stateAt", function(object, t) standardGeneric("stateAt"))
setGeneric("turningTimes", function(object) standardGeneric("turningTimes"))
setGeneric("summaryRow", function(object) standardGeneric("summaryRow"))

setMethod(
  "bankAt", "BankProgram",
  function(object, pulledUp) {
    if (isTRUE(object@switchAfterPullUp) && isTRUE(pulledUp)) {
      object@bank2
    } else {
      object@bank1
    }
  }
)

setMethod(
  "runEntry", "EntryCase",
  function(object, label = "") {
    veh <- object@vehicle
    dt <- object@dt
    n <- ceiling(object@tmax / dt) + 1L
    
    M <- matrix(
      NA_real_,
      nrow = n,
      ncol = 6,
      dimnames = list(
        NULL,
        c("time", "h", "s", "v", "gamma", "bank")
      )
    )
    
    y <- c(
      object@h0,
      0,
      object@v0,
      object@gamma0
    )
    
    t <- 0
    k <- 1L
    pulled <- y[4] > 0
    
    M[1, ] <- c(0, y, object@bank@bank1)
    
    while (k < n) {
      if (!pulled && y[4] > 0) {
        pulled <- TRUE
      }
      
      bank_deg <- bankAt(object@bank, pulled)
      sigma_rad <- bank_deg * pi / 180
      
      k1 <- entry_derivs(y, veh@beta, veh@LD, sigma_rad)
      k2 <- entry_derivs(
        y + dt / 2 * k1,
        veh@beta, veh@LD, sigma_rad
      )
      k3 <- entry_derivs(
        y + dt / 2 * k2,
        veh@beta, veh@LD, sigma_rad
      )
      k4 <- entry_derivs(
        y + dt * k3,
        veh@beta, veh@LD, sigma_rad
      )
      
      ynew <- y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
      ynew[3] <- max(ynew[3], 1)
      
      k <- k + 1L
      
      # Interpolate exactly to the 20 km cutoff.
      if (ynew[1] <= H_END && y[1] > H_END) {
        denom <- y[1] - ynew[1]
        
        frac <- if (denom == 0) {
          0
        } else {
          (y[1] - H_END) / denom
        }
        
        frac <- min(max(frac, 0), 1)
        
        M[k, ] <- c(
          t + frac * dt,
          y + frac * (ynew - y),
          bank_deg
        )
        
        break
      }
      
      t <- t + dt
      y <- ynew
      M[k, ] <- c(t, y, bank_deg)
    }
    
    dat <- as.data.frame(M[seq_len(k), , drop = FALSE])
    
    dat$rho <- density_vec(dat$h)
    dat$q <- 0.5 * dat$rho * dat$v^2
    dat$aD <- dat$q / veh@beta
    dat$aL <- veh@LD * dat$aD
    
    dat$load_g <- sqrt(dat$aD^2 + dat$aL^2) / G0
    
    dat$heat <- SG_K *
      sqrt(dat$rho / veh@noseRadius) *
      dat$v^3
    
    dat$heat_load <- c(
      0,
      cumsum(
        diff(dat$time) *
          (head(dat$heat, -1) + tail(dat$heat, -1)) / 2
      )
    )
    
    dat$energy <- 0.5 * dat$v^2 - MU / (RE + dat$h)
    
    new("Trajectory", data = dat, label = label)
  }
)

setMethod(
  "stateAt", "Trajectory",
  function(object, t) {
    dat <- object@data
    n <- nrow(dat)
    
    if (n == 0) {
      return(list())
    }
    
    if (n == 1) {
      return(as.list(dat[1, ]))
    }
    
    tt <- min(max(t, dat$time[1]), dat$time[n])
    
    i <- findInterval(tt, dat$time)
    i <- min(max(i, 1L), n - 1L)
    
    dt_seg <- dat$time[i + 1] - dat$time[i]
    w <- if (dt_seg == 0) {
      0
    } else {
      (tt - dat$time[i]) / dt_seg
    }
    
    out <- lapply(dat, function(col) {
      if (is.numeric(col)) {
        col[i] * (1 - w) + col[i + 1] * w
      } else {
        col[i]
      }
    })
    
    out
  }
)

setMethod(
  "turningTimes", "Trajectory",
  function(object) {
    dat <- object@data
    gamma <- dat$gamma
    n <- length(gamma)
    
    if (n < 2) {
      return(list(bottom = integer(0), top = integer(0)))
    }
    
    find_crossings <- function(from_negative_to_positive) {
      idx <- integer(0)
      
      for (j in seq_len(n - 1)) {
        a <- gamma[j]
        b <- gamma[j + 1]
        
        if (from_negative_to_positive) {
          if (a <= 0 && b > 0) {
            idx <- c(idx, j + 1)
          }
        } else {
          if (a > 0 && b <= 0) {
            idx <- c(idx, j + 1)
          }
        }
      }
      
      idx
    }
    
    list(
      bottom = find_crossings(TRUE),
      top = find_crossings(FALSE)
    )
  }
)

setMethod(
  "summaryRow", "Trajectory",
  function(object) {
    dat <- object@data
    
    data.frame(
      Trajectory = object@label,
      `Peak aerodynamic load (g)` = max(dat$load_g),
      `Peak heat flux (MW/m2)` = max(dat$heat) / 1e6,
      `Integrated heat proxy (MJ/m2)` = tail(dat$heat_load, 1) / 1e6,
      `Minimum altitude (km)` = min(dat$h) / 1000,
      `Final altitude (km)` = tail(dat$h, 1) / 1000,
      `End time (s)` = tail(dat$time, 1),
      `Reached 20 km` = tail(dat$h, 1) <= H_END + 50,
      check.names = FALSE
    )
  }
)

make_case <- function(
    angle_deg,
    speed_kms,
    beta,
    LD,
    bank1,
    bank2,
    switch_bank) {
  new(
    "EntryCase",
    vehicle = new(
      "Vehicle",
      beta = beta,
      LD = LD,
      noseRadius = NOSE_RADIUS
    ),
    bank = new(
      "BankProgram",
      bank1 = bank1,
      bank2 = bank2,
      switchAfterPullUp = switch_bank
    ),
    h0 = H_ENTRY,
    v0 = speed_kms * 1000,
    gamma0 = angle_deg * pi / 180,
    tmax = 3000,
    dt = 0.25
  )
}

EQ <- function(text) {
  div(class = "equation", text)
}

# ============================================================================
# UI
# ============================================================================

ui <- fluidPage(
  withMathJax(),
  
  tags$head(
    tags$style(HTML("
      body { color: #243348; }
      .tab-content { padding-top: 16px; }
      .notice {
        background: #fff6dc;
        border-left: 5px solid #dbab36;
        padding: 14px;
        margin-bottom: 16px;
      }
      .explain {
        background: #edf6ff;
        padding: 15px;
        border-radius: 7px;
        margin: 12px 0;
      }
      .equation {
        background: #f5f8fc;
        border-left: 4px solid #2779bd;
        padding: 12px 18px;
        margin: 14px 0;
        overflow-x: auto;
      }
      .status {
        padding: 12px;
        background: #eaf5ef;
        border-radius: 6px;
        margin-top: 12px;
      }
    "))
  ),
  
  titlePanel("Orion-Style Atmospheric Skip Entry"),
  
  div(
    class = "notice",
    strong("Educational model, not a mission prediction. "),
    "The atmosphere is not a solid surface: lift bends the path while ",
    "drag removes energy. Real Orion flies closed-loop guidance that ",
    "continuously adjusts bank angle; here bank is fixed, with an optional ",
    "single change after the first pull-up. The simulation stops at 20 km."
  ),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      
      h4("Entry conditions"),
      
      sliderInput(
        "angle",
        "Entry flight-path angle (deg)",
        min = -7.5,
        max = -5,
        value = -6.2,
        step = 0.05
      ),
      
      sliderInput(
        "speed0",
        "Entry speed (km/s)",
        min = 10,
        max = 11.5,
        value = 11,
        step = 0.05
      ),
      
      sliderInput(
        "LD",
        "Lift-to-drag ratio",
        min = 0,
        max = 0.5,
        value = 0.30,
        step = 0.01
      ),
      
      sliderInput(
        "bank",
        "Bank angle: 0 = lift up, 180 = lift down (deg)",
        min = 0,
        max = 180,
        value = 45,
        step = 5
      ),
      
      checkboxInput(
        "switch",
        "Change bank after the first pull-up",
        FALSE
      ),
      
      conditionalPanel(
        "input.switch",
        sliderInput(
          "bank2",
          "Bank angle after pull-up (deg)",
          min = 0,
          max = 180,
          value = 90,
          step = 5
        )
      ),
      
      sliderInput(
        "beta",
        "Ballistic coefficient (kg/m^2)",
        min = 250,
        max = 600,
        value = 350,
        step = 10
      ),
      
      p("Entry interface: 121.9 km (400,000 ft)."),
      
      checkboxInput(
        "comparison",
        "Show zero-lift comparison",
        TRUE
      ),
      
      checkboxInput(
        "equal_scale",
        "Equal horizontal and vertical scale",
        FALSE
      ),
      
      hr(),
      
      actionButton("play", "Play"),
      actionButton("reset", "Reset"),
      
      sliderInput(
        "playback",
        "Simulation seconds per real second",
        min = 5,
        max = 200,
        value = 40,
        step = 5
      ),
      
      sliderInput(
        "seek",
        "Seek to time (s), then click Apply",
        min = 0,
        max = 1800,
        value = 0,
        step = 1
      ),
      
      actionButton("apply_seek", "Apply seek"),
      
      div(
        class = "status",
        textOutput("clock")
      ),
      
      verbatimTextOutput("readout")
    ),
    
    mainPanel(
      width = 9,
      
      tabsetPanel(
        tabPanel(
          "Animated trajectory",
          plotOutput("trajectory", height = "480px"),
          uiOutput("phase")
        ),
        
        tabPanel(
          "Speed, loads, and heating",
          plotOutput("profiles", height = "750px")
        ),
        
        tabPanel(
          "Energy and summary",
          plotOutput("energy", height = "350px"),
          tableOutput("summary"),
          textOutput("outcome")
        ),
        
        tabPanel(
          "Physics and mathematics",
          
          h2("Part A. The idea in plain words"),
          
          h4("Why does the capsule go back up?"),
          p(
            "At lunar-return speed, about 11 km/s, the capsule moves nearly ",
            "sideways relative to the ground. Air pushes on its tilted heat ",
            "shield. Part of that force slows it down as drag; another part ",
            "acts perpendicular to the motion as lift. With lift directed ",
            "upward, the path bends upward, producing a skip."
          ),
          
          h4("What does banking do?"),
          p(
            "The capsule rolls about its velocity vector. Rolling rotates ",
            "the lift vector: bank 0 gives maximum upward lift, 90 degrees ",
            "gives no vertical lift, and 180 degrees gives downward lift."
          ),
          
          h4("Why slow down in two dips?"),
          p(
            "Each passage through denser air removes kinetic energy. A skip ",
            "splits braking into two pulses, which can reduce peak heating ",
            "and aerodynamic load relative to a continuous descent."
          ),
          
          h4("What about heat and g-load?"),
          p(
            "Deeper, faster flight generally means more heating and higher ",
            "aerodynamic load. The heating curve may show two peaks, one ",
            "for each atmospheric pass. Drag removes energy even during ",
            "the climb."
          ),
          
          hr(),
          
          h2("Part B. Physics and mathematics"),
          
          h4("1. Drag, lift, and ballistic coefficient"),
          EQ(r"---(
            $$q=\tfrac12\rho(h)v^2,\qquad
            \beta=\frac{m}{C_DA},\qquad
            a_D=\frac{q}{\beta},\qquad
            a_{L,\mathrm{vert}}=
            \frac{L}{D}a_D\cos\sigma.$$
          )---"),
          p(
            "Bank angle sigma rotates lift about the velocity vector. ",
            "Sigma = 0 is full upward lift; sigma = 90 degrees gives no ",
            "vertical lift; sigma = 180 degrees gives downward lift."
          ),
          
          h4("2. Atmosphere"),
          EQ(r"---(
            $$\ln\rho(h)=\ln\rho_i+
            \frac{h-h_i}{h_{i+1}-h_i}
            \left(\ln\rho_{i+1}-\ln\rho_i\right),
            \quad h_i\le h<h_{i+1}.$$
          )---"),
          p(
            "The atmosphere table spans 0-130 km at 10 km intervals, with ",
            "log-linear interpolation. This is an approximation, not a ",
            "full US Standard Atmosphere implementation."
          ),
          
          h4("3. Curved-Earth equations of motion"),
          EQ(r"---(
            $$r=R_E+h,\qquad g=\frac{\mu}{r^2}$$
            $$\dot h=v\sin\gamma,\qquad
            \dot s=\frac{R_E}{r}v\cos\gamma$$
            $$\dot v=-a_D-g\sin\gamma$$
            $$\dot\gamma=
            \frac{a_{L,\mathrm{vert}}}{v}+
            \left(\frac vr-\frac gv\right)\cos\gamma.$$
          )---"),
          p(
            "The term v/r - g/v represents centrifugal relief minus ",
            "gravitational turning. Near orbital speed, v^2/r approaches g, ",
            "so little lift is required to begin climbing."
          ),
          
          h4("4. Local skip condition"),
          EQ(r"---(
            $$\left.\ddot h\right|_{\gamma=0}
            =a_{L,\mathrm{vert}}+\frac{v^2}{r}-g(h)$$
            $$a_{L,\mathrm{vert}}+\frac{v^2}{r}>g
            \Rightarrow
            \text{local altitude minimum}.$$
          )---"),
          p(
            "This is a local turning condition, not a guarantee of a ",
            "survivable, controlled, or accurately targeted landing."
          ),
          
          h4("5. Energy bookkeeping"),
          EQ(r"---(
            $$\mathcal E=\frac{v^2}{2}-\frac{\mu}{r},\qquad
            \frac{d\mathcal E}{dt}=-a_Dv\le0.$$
          )---"),
          p(
            "Lift is perpendicular to velocity and does no work. Drag ",
            "reduces total mechanical energy, although kinetic and potential ",
            "energy can exchange during a climb."
          ),
          
          h4("6. Heating proxy"),
          EQ(r"---(
            $$\dot q_{\mathrm{conv}}=
            k\sqrt{\frac{\rho}{R_n}}v^3,\qquad
            k=1.7415\times10^{-4}\ \mathrm{SI}.$$
          )---"),
          p(
            "This is a stagnation-point convective-heating estimate. At ",
            "lunar-return speeds, radiative heating, ablation, chemistry, ",
            "and shock-layer effects are also important and are not modeled."
          ),
          
          h4("7. Aerodynamic load"),
          EQ(r"---(
            $$n_{\mathrm{aero}}=
            \frac{\sqrt{a_D^2+a_L^2}}{g_0}.$$
          )---"),
          p(
            "This is aerodynamic load, not total sensed acceleration. ",
            "Gravity is treated separately in the equations of motion."
          ),
          
          h4("8. Numerical method"),
          EQ(r"---(
            $$y_{k+1}=y_k+\frac{\Delta t}{6}
            \left(k_1+2k_2+2k_3+k_4\right),
            \qquad\Delta t=0.25\ \mathrm{s}.$$
          )---"),
          p(
            "The final integration step is linearly interpolated to reach ",
            "exactly 20 km."
          ),
          
          h4("9. Remaining differences from a real vehicle"),
          tags$ul(
            tags$li("No Earth rotation, winds, or out-of-plane motion."),
            tags$li(
              "Constant L/D and ballistic coefficient; real values vary ",
              "with Mach number and angle of attack."
            ),
            tags$li(
              "Fixed bank program rather than closed-loop predictor-",
              "corrector guidance."
            ),
            tags$li(
              "Peak load can exceed Orion-like limits because bank is not ",
              "modulated to constrain it."
            )
          ),
          
          p(
            "NASA reference: ",
            tags$a(
              href = paste0(
                "https://www.nasa.gov/missions/",
                "orion-spacecraft-to-test-new-entry-technique-",
                "on-artemis-i-mission/"
              ),
              target = "_blank",
              "Orion's skip-entry technique"
            )
          )
        )
      )
    )
  )
)

# ============================================================================
# SERVER
# ============================================================================

server <- function(input, output, session) {
  
  physics <- debounce(
    reactive({
      list(
        angle = input$angle,
        speed = input$speed0,
        LD = input$LD,
        bank = input$bank,
        bank2 = input$bank2,
        switch = isTRUE(input$switch),
        beta = input$beta
      )
    }),
    300
  )
  
  trajectories <- reactive({
    p <- physics()
    
    bank2 <- if (is.null(p$bank2)) {
      p$bank
    } else {
      p$bank2
    }
    
    skip <- runEntry(
      make_case(
        p$angle,
        p$speed,
        p$beta,
        p$LD,
        p$bank,
        bank2,
        p$switch
      ),
      "Banked entry"
    )
    
    direct <- runEntry(
      make_case(
        p$angle,
        p$speed,
        p$beta,
        0,
        0,
        0,
        FALSE
      ),
      "Zero lift"
    )
    
    list(
      skip = skip,
      direct = direct
    )
  })
  
  rv <- reactiveValues(
    time = 0,
    playing = FALSE,
    wall = NULL
  )
  
  time_slow <- throttle(
    reactive(rv$time),
    250
  )
  
  horizon <- reactive({
    tr <- trajectories()
    
    ts <- tail(tr$skip@data$time, 1)
    td <- tail(tr$direct@data$time, 1)
    
    h <- if (isTRUE(input$comparison)) {
      max(ts, td)
    } else {
      ts
    }
    
    if (!is.finite(h) || h <= 0) {
      0
    } else {
      h
    }
  })
  
  set_play_label <- function(playing) {
    updateActionButton(
      session,
      "play",
      label = if (playing) "Pause" else "Play"
    )
  }
  
  observeEvent(physics(), {
    rv$playing <- FALSE
    rv$time <- 0
    rv$wall <- NULL
    
    set_play_label(FALSE)
    
    updateSliderInput(
      session,
      "seek",
      max = max(1, floor(horizon())),
      value = 0
    )
  })
  
  observeEvent(input$play, {
    if (isTRUE(rv$playing)) {
      rv$playing <- FALSE
      rv$wall <- NULL
      set_play_label(FALSE)
    } else {
      if (rv$time >= horizon()) {
        rv$time <- 0
      }
      
      rv$wall <- proc.time()[["elapsed"]]
      rv$playing <- TRUE
      set_play_label(TRUE)
    }
  })
  
  observeEvent(input$reset, {
    rv$playing <- FALSE
    rv$time <- 0
    rv$wall <- NULL
    
    set_play_label(FALSE)
    
    updateSliderInput(
      session,
      "seek",
      value = 0
    )
  })
  
  observeEvent(input$apply_seek, {
    rv$playing <- FALSE
    rv$wall <- NULL
    
    rv$time <- max(
      0,
      min(input$seek, horizon())
    )
    
    set_play_label(FALSE)
  })
  
  observe({
    req(isTRUE(rv$playing))
    
    invalidateLater(50, session)
    
    isolate({
      now <- proc.time()[["elapsed"]]
      hmax <- horizon()
      
      newt <- rv$time +
        (now - rv$wall) * input$playback
      
      rv$wall <- now
      
      if (newt >= hmax) {
        rv$time <- hmax
        rv$playing <- FALSE
        rv$wall <- NULL
        set_play_label(FALSE)
      } else {
        rv$time <- newt
      }
    })
  })
  
  output$clock <- renderText({
    sprintf(
      "Time: %.1f / %.1f s | %s",
      rv$time,
      horizon(),
      if (isTRUE(rv$playing)) "Playing" else "Paused"
    )
  })
  
  output$readout <- renderText({
    p <- stateAt(trajectories()$skip, rv$time)
    
    sprintf(
      paste(
        "Altitude: %.1f km",
        "Speed: %.2f km/s",
        "Flight-path angle: %.2f deg",
        "Bank angle: %.0f deg",
        "Aerodynamic load: %.2f g",
        "Heat-flux proxy: %.3f MW/m^2",
        "Integrated heat proxy: %.1f MJ/m^2",
        sep = "\n"
      ),
      p$h / 1000,
      p$v / 1000,
      p$gamma * 180 / pi,
      p$bank,
      p$load_g,
      p$heat / 1e6,
      p$heat_load / 1e6
    )
  })
  
  output$trajectory <- renderPlot({
    tr <- trajectories()
    a <- tr$skip@data
    b <- tr$direct@data
    comp <- isTRUE(input$comparison)
    
    sel <- if (comp) {
      rbind(a, b)
    } else {
      a
    }
    
    xmax <- max(1, max(sel$s) / 1000)
    ymax <- max(150, max(sel$h) / 1000) * 1.08
    
    oldpar <- par(mar = c(4.5, 4.5, 4, 1))
    on.exit(par(oldpar))
    
    plot(
      NA,
      xlim = c(0, xmax),
      ylim = c(0, ymax),
      xlab = "Surface downrange distance (km)",
      ylab = "Altitude above spherical Earth (km)",
      main = "Atmospheric skip: descent, climb, and return",
      asp = if (isTRUE(input$equal_scale)) 1 else NA,
      xaxs = "i",
      yaxs = "i"
    )
    
    usr <- par("usr")
    
    # Density shading: bottom = dense, top = thin.
    hh <- seq(0, ymax, length.out = 200) * 1000
    lg <- log10(density_vec(hh))
    shade <- pmin(1, pmax(0, (lg + 7) / 7))
    
    alpha <- 0.03 + 0.5 * shade
    alpha_hex <- sprintf(
      "%02X",
      round(255 * alpha)
    )
    
    cols <- paste0("#65afe0", alpha_hex)
    
    rasterImage(
      as.raster(matrix(cols, ncol = 1)),
      usr[1],
      usr[3],
      usr[2],
      usr[4],
      interpolate = TRUE
    )
    
    abline(h = 0, col = "#657441", lwd = 4)
    abline(h = 20, col = "#888888", lty = 3)
    abline(
      h = H_ENTRY / 1000,
      col = "#aaaaaa",
      lty = 3
    )
    
    text(
      usr[1] + 0.01 * diff(usr[1:2]),
      22,
      "20 km: simulation ends",
      adj = c(0, 0),
      cex = 0.8,
      col = "#555555"
    )
    
    text(
      usr[1] + 0.01 * diff(usr[1:2]),
      H_ENTRY / 1000 + 2,
      "entry interface",
      adj = c(0, 0),
      cex = 0.8,
      col = "#555555"
    )
    
    draw_track <- function(traj, color, light_color, symbol) {
      dat <- traj@data
      
      lines(
        dat$s / 1000,
        dat$h / 1000,
        col = light_color,
        lwd = 2
      )
      
      p <- stateAt(traj, rv$time)
      
      past <- dat[dat$time <= rv$time, , drop = FALSE]
      
      if (nrow(past) >= 1) {
        lines(
          c(past$s, p$s) / 1000,
          c(past$h, p$h) / 1000,
          col = color,
          lwd = 3
        )
      }
      
      points(
        p$s / 1000,
        p$h / 1000,
        pch = symbol,
        bg = color,
        col = "white",
        cex = 2
      )
    }
    
    if (comp) {
      draw_track(
        tr$direct,
        COL_DIRECT,
        COL_DIRECT_LIGHT,
        24
      )
    }
    
    draw_track(
      tr$skip,
      COL_SKIP,
      COL_SKIP_LIGHT,
      21
    )
    
    turns <- turningTimes(tr$skip)
    
    if (length(turns$bottom)) {
      k <- turns$bottom[1]
      
      points(
        a$s[k] / 1000,
        a$h[k] / 1000,
        pch = 1,
        col = COL_SKIP,
        cex = 1.6
      )
      
      text(
        a$s[k] / 1000,
        a$h[k] / 1000,
        "First pull-up",
        pos = 3,
        cex = 0.8,
        col = COL_SKIP
      )
    }
    
    legend(
      "topright",
      legend = if (comp) {
        c("Banked entry", "Zero-lift comparison")
      } else {
        "Banked entry"
      },
      col = if (comp) {
        c(COL_SKIP, COL_DIRECT)
      } else {
        COL_SKIP
      },
      lwd = 3,
      bty = "n"
    )
    
    mtext(
      if (isTRUE(input$equal_scale)) {
        "Equal scales; altitude range looks very small."
      } else {
        "Altitude is visually exaggerated. Unwrapped ground-track view."
      },
      side = 3,
      line = 0.3,
      cex = 0.8
    )
  })
  
  output$phase <- renderUI({
    traj <- trajectories()$skip
    dat <- traj@data
    p <- stateAt(traj, rv$time)
    
    txt <- if (rv$time >= tail(dat$time, 1) - 1e-6) {
      if (tail(dat$h, 1) <= H_END + 50) {
        "The capsule has reached the 20 km cutoff; the marker is held there."
      } else {
        paste(
          "The 3000 s time limit was reached before returning to 20 km. ",
          "The vehicle is probably on a long exo-atmospheric arc."
        )
      }
    } else if (p$gamma > 0) {
      paste(
        "Climbing: density falls, so drag and heating weaken. ",
        "Drag still removes energy."
      )
    } else if (any(dat$gamma[dat$time <= rv$time] > 0)) {
      paste(
        "Descending again after a climb: density rises and a second ",
        "heating pulse may follow."
      )
    } else {
      paste(
        "Initial descent: density is rising; drag slows the capsule and ",
        "lift bends the path."
      )
    }
    
    div(
      class = "explain",
      strong("What you are seeing: "),
      txt
    )
  })
  
  output$profiles <- renderPlot({
    tr <- trajectories()
    a <- tr$skip@data
    b <- tr$direct@data
    comp <- isTRUE(input$comparison)
    tnow <- time_slow()
    
    oldpar <- par(
      mfrow = c(2, 2),
      mar = c(4.5, 4.5, 3, 1)
    )
    on.exit(par(oldpar))
    
    panel <- function(field, mult, title, label) {
      vals <- a[[field]] * mult
      
      if (comp) {
        vals <- c(vals, b[[field]] * mult)
      }
      
      yr <- range(c(0, vals), finite = TRUE)
      
      if (diff(yr) == 0) {
        yr <- c(0, 1)
      }
      
      plot(
        a$time,
        a[[field]] * mult,
        type = "l",
        lwd = 2,
        col = COL_SKIP,
        xlim = c(0, max(1, horizon())),
        ylim = yr,
        xlab = "Time (s)",
        ylab = label,
        main = title
      )
      
      if (comp) {
        lines(
          b$time,
          b[[field]] * mult,
          col = COL_DIRECT,
          lwd = 2,
          lty = 2
        )
      }
      
      abline(
        v = tnow,
        lty = 3,
        col = "#555555"
      )
      
      p <- stateAt(tr$skip, tnow)
      
      points(
        p$time,
        p[[field]] * mult,
        pch = 19,
        col = COL_SKIP
      )
      
      grid(col = "#dddddd")
    }
    
    panel(
      "h",
      1 / 1000,
      "Altitude",
      "Altitude (km)"
    )
    
    panel(
      "v",
      1 / 1000,
      "Speed",
      "Speed (km/s)"
    )
    
    panel(
      "load_g",
      1,
      "Aerodynamic load",
      "Load (standard g)"
    )
    
    panel(
      "heat",
      1 / 1e6,
      "Convective-heating proxy",
      "Heat flux (MW/m^2)"
    )
  })
  
  output$energy <- renderPlot({
    tr <- trajectories()
    a <- tr$skip@data
    b <- tr$direct@data
    comp <- isTRUE(input$comparison)
    
    delta_a <- (a$energy - a$energy[1]) / 1e6
    delta_b <- (b$energy - b$energy[1]) / 1e6
    
    ymax <- max(
      abs(delta_a),
      if (comp) abs(delta_b) else 0,
      1
    )
    
    plot(
      a$time,
      delta_a,
      type = "l",
      lwd = 3,
      col = COL_SKIP,
      xlim = c(0, max(1, horizon())),
      ylim = c(-ymax, ymax),
      xlab = "Time (s)",
      ylab = "Change in specific mechanical energy (MJ/kg)",
      main = "Energy changes during climbs; drag reduces total energy"
    )
    
    abline(h = 0, col = "#888888", lty = 2)
    
    if (comp) {
      lines(
        b$time,
        delta_b,
        col = COL_DIRECT,
        lwd = 2,
        lty = 2
      )
    }
    
    abline(
      v = time_slow(),
      col = "#555555",
      lty = 3
    )
    
    grid(col = "#dddddd")
  })
  
  output$summary <- renderTable({
    tr <- trajectories()
    
    res <- summaryRow(tr$skip)
    
    if (isTRUE(input$comparison)) {
      res <- rbind(
        res,
        summaryRow(tr$direct)
      )
    }
    
    res
  }, digits = 2, rownames = FALSE)
  
  output$outcome <- renderText({
    traj <- trajectories()$skip
    dat <- traj@data
    turns <- turningTimes(traj)
    
    if (tail(dat$h, 1) > H_END + 50) {
      paste(
        "The trajectory did not reach 20 km within 3000 s. This is a very ",
        "high, long arc, possibly escape-like, rather than a normal skip. ",
        "Heat totals cover only the simulated interval."
      )
    } else if (!length(turns$bottom)) {
      paste(
        "No altitude reversal occurred: continuous descent, not a skip. ",
        "Heat totals cover entry down to 20 km."
      )
    } else {
      sprintf(
        paste(
          "An altitude reversal occurred: minimum %.1f km, then a climb ",
          "to %.1f km. Heat totals cover entry down to 20 km."
        ),
        min(dat$h[seq_len(turns$bottom[1])]) / 1000,
        max(dat$h[turns$bottom[1]:nrow(dat)]) / 1000
      )
    }
  })
}

shinyApp(ui = ui, server = server)