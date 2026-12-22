plugins {
    kotlin("jvm") version "2.0.21"
}

repositories {
    mavenCentral()
}

dependencies {
    testImplementation("org.junit.jupiter:junit-jupiter:5.10.2")
}

kotlin {
    jvmToolchain(17)
}

tasks.test {
    useJUnitPlatform()
}

tasks.register<JavaExec>("runDemo") {
    group = "application"
    description = "Runs the single-chain and coupled meeting-time demo"
    mainClass.set("phylotree.demo.DemoKt")
    classpath = sourceSets.main.get().runtimeClasspath
}
